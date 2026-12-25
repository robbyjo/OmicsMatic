/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.genetics.PlinkBedSubset.*;
import static org.jlinalg.cli.FollowupSupport.*;

/** Select samples and markers without changing packed call codes or BIM allele order. */
final class PlinkSubset {
    private PlinkSubset() {}
    static final Set<String> ALLOWED = Set.of("task","engine","options-file","bfile","genome-build","out",
            "extract","exclude","exclude-range","keep","remove");
    static final String HELP = """
            plink-tools --task subset --bfile PREFIX --genome-build GRCh37|GRCh38 --out NEW
              Native BED-to-BED selection. Use at least one headerless list, optionally .gz:
              --extract IDS or --exclude IDS (one variant ID per line)
              --keep PAIRS or --remove PAIRS (FID IID)
              --exclude-range RANGES (autosome first_bp last_bp label, 1-based inclusive)
              Exclusions win. Output NEW/panel.bed, .bim and .fam keep source order and alleles.
              Inspect selection.tsv, unmatched.tsv and WARNINGS.md. Keep genotype data private.
              See docs/literature/plink-subset.md.
            """;

    private record Pair(String fid, String iid) {}

    private static final class Selection<K> {
        private final String name;
        private final Set<K> requested = new LinkedHashSet<>();
        private final Set<K> found = new HashSet<>();

        Selection(String name) { this.name = name; }
        void add(K key) throws IOException {
            if (!requested.add(key)) throw new IOException("Duplicate selector in --" + name);
        }
        boolean match(K key) throws IOException {
            if (!requested.contains(key)) return false;
            if (!found.add(key)) throw new IOException("Ambiguous panel ID matched --" + name + " more than once");
            return true;
        }
        boolean active() { return !requested.isEmpty(); }
        void report(VariantScoreAnalysis.TableWriter table, List<String> warnings) throws IOException {
            int missing = requested.size() - found.size();
            if (missing == 0) return;
            warnings.add("Unmatched --" + name + " entries: " + missing + " of " + requested.size()
                    + ". Check unmatched.tsv, the build and exact identifiers before using the panel.");
            for (K key : requested) if (!found.contains(key)) {
                if (key instanceof Pair p) table.printRecord(name,p.fid(),p.iid(),"");
                else table.printRecord(name,"","",key);
            }
        }
    }

    private final Selection<Pair> keep = new Selection<>("keep"), remove = new Selection<>("remove");
    private final Selection<String> extract = new Selection<>("extract"), exclude = new Selection<>("exclude");
    private final Map<String,Pin> pins = new LinkedHashMap<>();
    private final Map<String,Long> counts = new LinkedHashMap<>();
    private final List<Range> ranges = new ArrayList<>();

    static int run(PlinkToolsCli.Parsed parsed, PrintStream out, PrintStream err) {
        var opts = parsed.options();
        return VariantScoreAnalysis.execute("plink-tools","subset",opts,out,err,(dir,meta,warnings) -> {
            PlinkToolsCli.validateOptions(opts,ALLOWED);
            if (!"native".equals(opts.getOrDefault("engine","native"))) throw new IOException("Use --engine native");
            String build = required(opts,"genome-build");
            if (!Set.of("GRCh37","GRCh38").contains(build)) throw new IOException("Specify GRCh37 or GRCh38");
            meta.put("genome_build",build);
            meta.put("engine","native");
            if (parsed.recipeSha256() != null) meta.put("options_file_sha256",parsed.recipeSha256());
            new PlinkSubset().write(opts,dir,meta,warnings);
        });
    }

    private void write(Map<String,String> opts, Path dir, Map<String,Object> meta,
                       List<String> warnings) throws IOException {
        Path prefix = Path.of(required(opts,"bfile")).toAbsolutePath().normalize();
        for (String arg : List.of("keep","remove","extract","exclude","exclude-range")) {
            if (opts.containsKey(arg)) readSelection(arg, AnalysisFileSupport.input(opts,arg));
        }
        if (pins.isEmpty()) throw new IOException("Provide at least one sample, marker or range filter");
        for (String ext : List.of("fam","bim","bed")) pins.put(ext, Pin.read(Path.of(prefix+"."+ext)));
        var hashes = new LinkedHashMap<String,String>();
        pins.forEach((k,p) -> hashes.put(k,p.sha256()));
        meta.put("input_sha256",hashes);
        try (var bed = PlinkBedDataset.open(prefix,Set.of())) {
            Projection projection = samples(bed,dir);
            variants(bed,projection,dir);
        }
        for (var p : pins.values()) p.check();
        try (var panel = PlinkBedDataset.open(dir.resolve("panel"),Set.of())) {
            if (panel.samples().size() != counts.get("samples_kept") || panel.variantCount() != counts.get("variants_kept"))
                throw new IOException("Output dimensions disagree with the selection");
            panel.readPackedRow(panel.variantCount()-1);
        }
        try (var table = VariantScoreAnalysis.output(dir,"unmatched.tsv","filter","fid","iid","variant")) {
            keep.report(table,warnings);
            remove.report(table,warnings);
            extract.report(table,warnings);
            exclude.report(table,warnings);
        }
        try (var report = VariantScoreAnalysis.output(dir,"selection.tsv","measure","count")) {
            for (var e : counts.entrySet()) report.printRecord(e.getKey(), e.getValue());
        }
        meta.put("selection",counts);
        if (!ranges.isEmpty() && counts.get("variants_in_ranges") == 0)
            warnings.add("No variants intersected the supplied ranges. Verify the chromosome and assembly.");
        warnings.add("Keep the genotype panel, pedigree and ID lists private. Verify the declared assembly. "
                + "BIM alleles, parent IDs and phenotypes are unchanged. Check for absent parents after selection.");
    }

    private void readSelection(String name, Pin pin) throws IOException {
        pins.put(name,pin);
        int fields = switch (name) {
            case "keep","remove" -> 2;
            case "exclude-range" -> 4;
            default -> 1;
        };
        int n = 0;
        try (var in = textReader(pin.path())) {
            for (String line; (line = in.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] f = split(line,fields,name);
                if (f[0].startsWith("#") || (fields==2 && f[0].equals("FID") && f[1].equals("IID")))
                    throw new IOException("Remove headers from --"+name);
                switch (name) {
                    case "keep" -> keep.add(new Pair(f[0],f[1]));
                    case "remove" -> remove.add(new Pair(f[0],f[1]));
                    case "exclude-range" -> ranges.add(new Range(autosome(f[0]),Long.parseLong(f[1]),Long.parseLong(f[2])));
                    default -> {
                        if (f[0].equals(".")) throw new IOException("Use resolved variant IDs for --"+name);
                        (name.equals("extract") ? extract : exclude).add(f[0]);
                    }
                }
                n++;
            }
        }
        if (n == 0) throw new IOException("Provide a nonempty list for --"+name);
        counts.put(name.replace('-','_')+"_requested",(long)n);
    }

    private static String[] split(String line,int fields,String source) throws IOException {
        String[] f = line.strip().split("[ \\t]+");
        if (f.length != fields) throw new IOException("Expected "+fields+" fields per row in "+source);
        return f;
    }

    private static int autosome(String text) throws IOException {
        String code = text.regionMatches(true,0,"chr",0,3) ? text.substring(3) : text;
        try {
            int chr = Integer.parseInt(code);
            if (chr >= 1 && chr <= 22) return chr;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Range filters require human autosomes 1 to 22 in both BIM and ranges");
    }

    private Projection samples(PlinkBedDataset bed,Path dir) throws IOException {
        int[] indices = new int[bed.samples().size()];
        int rows = 0, kept = 0, removed = 0;
        try (var in = Files.newBufferedReader(pins.get("fam").path());
             var out = Files.newBufferedWriter(dir.resolve("panel.fam"))) {
            for (String line; (line = in.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] f = split(line,6,"FAM");
                var sample = bed.samples().get(rows);
                if (!sample.familyId().equals(f[0]) || !sample.individualId().equals(f[1]))
                    throw new IOException("FAM order changed during selection");
                Pair key = new Pair(f[0],f[1]);
                boolean eligible = !keep.active() || keep.match(key);
                boolean drop = remove.match(key);
                if (eligible && !drop) {
                    indices[kept++] = rows;
                    out.write(line);
                    out.write('\n');
                } else if (eligible) removed++;
                rows++;
            }
        }
        if (rows != indices.length || kept == 0) throw new IOException("No samples retained or FAM count changed");
        counts.put("samples_input",(long)rows);
        counts.put("samples_outside_keep",(long)rows - kept - removed);
        counts.put("samples_removed",(long)removed);
        counts.put("samples_kept",(long)kept);
        return new Projection(rows,Arrays.copyOf(indices,kept));
    }

    private void variants(PlinkBedDataset bed, Projection projection, Path dir) throws IOException {
        var mask = new Intervals(ranges);
        long rows = 0, outside = 0, byId = 0, inRanges = 0, byRange = 0, kept = 0;
        try (var in = Files.newBufferedReader(pins.get("bim").path());
             var bim = Files.newBufferedWriter(dir.resolve("panel.bim"));
             var packed = new BufferedOutputStream(Files.newOutputStream(dir.resolve("panel.bed")))) {
            packed.write(new byte[]{0x6c,0x1b,1});
            for (String line; (line = in.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] f = split(line,6,"BIM");
                boolean eligible = !extract.active() || extract.match(f[1]);
                boolean drop = exclude.match(f[1]);
                boolean masked = false;
                if (!ranges.isEmpty()) {
                    long bp = Long.parseLong(f[3]);
                    if (bp < 1) throw new IOException("Range filters require positive BIM positions");
                    masked = mask.contains(autosome(f[0]),bp);
                    if (masked) inRanges++;
                }
                if (!eligible) outside++;
                else if (drop) byId++;
                else if (masked) byRange++;
                else {
                    byte[] row = bed.readPackedRow(rows);
                    packed.write(projection.size() == bed.samples().size() ? row : projection.apply(row));
                    bim.write(line);
                    bim.write('\n');
                    kept++;
                }
                rows++;
            }
        }
        if (rows != bed.variantCount() || kept == 0)
            throw new IOException("No variants retained or BIM count changed. Check identifiers and ranges");
        counts.put("variants_input",rows);
        counts.put("variants_outside_extract",outside);
        counts.put("variants_excluded_by_id",byId);
        counts.put("variants_in_ranges",inRanges);
        counts.put("variants_excluded_by_range",byRange);
        counts.put("variants_kept",kept);
    }
}
