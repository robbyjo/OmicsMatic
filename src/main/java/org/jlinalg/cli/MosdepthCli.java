/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.BedCsiIndex;
import org.jlinalg.sequence.FastaIndexes;

final class MosdepthCli {
    private MosdepthCli() {}
    private static final String HELP = """
            mosdepth coverage --bam SORTED.bam|SORTED.cram --out NEW [--reference GENOME.fa]
              [--bed REGIONS.bed[.gz] | --window BASES] [--stat mean|median] [--thresholds 0,1,10]
              [--mapq 0] [--exclude-flags 1796] [--include-flags 0] [--per-base true|false]
              [--chrom CONTIG] [--fast-mode true|false] [--version 0.3.3|0.3.5|0.3.11]
            Native Java coverage from indexed local alignments. CRAM requires the matching FASTA
            and .fai. Whole-contig runs, half-open BED targets and nonoverlapping windows are supported.
            Results include per-base.bed.gz by default, regions.bed.gz for supplied targets and
            thresholds.bed.gz for requested depth cutoffs. Each BGZF BED has a CSI index.
            The default 0.3.11 static release writes a zero run for a contig without reads.
            The 0.3.3 and 0.3.5 static releases omit that run. Median is the lower middle depth,
            capped at 65535. Fast mode uses alignment spans including gaps and double-counts mates.
            SKIP3 identifies unavailable inputs or unsupported scope. FAIL2 identifies invalid
            data. Check WARNINGS.md and results/run.json. Fragment, quantization, D4 and
            whole-genome depth distribution outputs require the corresponding original mosdepth.
            """;
    private static final Set<String> OPTIONS = Set.of("bam","out","reference","bed","window","stat","thresholds",
            "mapq","exclude-flags","include-flags","per-base","chrom","fast-mode","version");
    private static final Set<String> ORIGINAL_OPTIONS = Set.of("--fragment-mode", "--quantize", "--d4",
            "--read-groups", "--min-frag-len", "--max-frag-len");
    private record Region(int start, int end, String name) {}
    private record Options(String version, String chrom, int window, boolean median, boolean perBase, boolean fast,
                           int mapq, int exclude, int include, int[] thresholds) {
        static Options parse(Map<String,String> o) throws IOException {
            String version = o.getOrDefault("version","0.3.11");
            if (!Set.of("0.3.3","0.3.5","0.3.11").contains(version)) {
                throw new VarDictFiles.Missing("Choose a supported --version or use the original mosdepth release for this workflow.");
            }
            String stat = o.getOrDefault("stat","mean");
            if (!Set.of("mean","median").contains(stat)) throw new IOException("Choose --stat mean or median.");
            int window = o.containsKey("window") ? FollowupSupport.integer(o,"window",0,1,Integer.MAX_VALUE) : 0;
            boolean target = window > 0 || o.containsKey("bed");
            if (window > 0 && o.containsKey("bed")) throw new IOException("Select either a BED or fixed-width windows.");
            boolean perBase = FollowupSupport.bool(o,"per-base",true);
            if (!target && (!perBase || o.containsKey("stat") || o.containsKey("thresholds"))) {
                throw new IOException("Supply --bed or --window for regional statistics and thresholds, or request per-base coverage.");
            }
            String chrom = o.get("chrom");
            int[] thresholds = o.containsKey("thresholds") ? Arrays.stream(o.get("thresholds").split(",",-1))
                    .mapToInt(Integer::parseInt).sorted().toArray() : new int[0];
            if (Arrays.stream(thresholds).anyMatch(x -> x < 0)) throw new IOException("Depth thresholds must be nonnegative integers.");
            return new Options(version, chrom, window, stat.equals("median"), perBase, FollowupSupport.bool(o,"fast-mode",false),
                    FollowupSupport.integer(o,"mapq",0,0,255),mask(o,"exclude-flags",1796),mask(o,"include-flags",0),thresholds);
        }
        private static int mask(Map<String,String> opts,String key,int fallback) throws IOException {
            String value = opts.getOrDefault(key,Integer.toString(fallback));
            int result = value.startsWith("0x") || value.startsWith("0X") ? Integer.parseInt(value.substring(2),16) : Integer.parseInt(value);
            if (result < 0 || result > 65535) throw new IOException("SAM flag masks must fit unsigned 16 bits.");
            return result;
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        if (!args[0].equals("coverage")) { err.println("SKIP3. Use mosdepth coverage for the native profile or install the original mosdepth for this operation."); return 3; }
        try {
            for (String arg : args) {
                if (ORIGINAL_OPTIONS.contains(arg)) {
                    err.println("SKIP3. " + arg + " requires the corresponding original mosdepth release. See mosdepth coverage --help for supported operations.");
                    return 3;
                }
            }
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            int[] exit = {2};
            FollowupSupport.transaction(Map.of("out",FollowupSupport.required(opts,"out")),"mosdepth-coverage",(dest,manifest) -> {
                Path scratch = Files.createTempDirectory(dest,".coverage-");
                var warnings = new ArrayList<String>();
                manifest.put("options",opts);
                try {
                    compute(opts, scratch, manifest, warnings);
                    Files.move(scratch.resolve("results"),dest.resolve("results"));
                    exit[0] = 0;
                } catch (VarDictFiles.Missing missing) {
                    warnings.add("SKIP3. " + missing.getMessage()); exit[0] = 3;
                } catch (IOException | RuntimeException invalid) {
                    warnings.add("FAIL2. " + invalid.getMessage() + " Verify the sorted alignment, index, reference and BED, then retry in a new directory.");
                } finally { PredictDbTraining.remove(scratch); }
                manifest.put("analysis_status",exit[0] == 2 ? "failed" : exit[0] == 3 ? "skipped" : warnings.isEmpty() ? "completed" : "completed-with-warnings");
                if (!warnings.isEmpty()) { Files.write(dest.resolve("WARNINGS.md"),warnings); warnings.forEach(err::println); }
            });
            if (exit[0] == 0) out.println("Wrote coverage to " + Path.of(opts.get("out"),"results"));
            return exit[0];
        } catch (Exception invalid) {
            err.println("FAIL2. " + invalid.getMessage() + " Check mosdepth coverage --help and use a new output directory.");
            return 2;
        }
    }

    private static Path input(Map<String,String> o,String key) throws IOException {
        return VarDictFiles.readable(Path.of(FollowupSupport.required(o,key)),"--"+key);
    }

    private static Map<String,List<Region>> readBed(Path bed,String version) throws IOException {
        Map<String,List<Region>> targets = new LinkedHashMap<>();
        long lineNumber = 0;
        try (var reader = FollowupSupport.textReader(bed)) {
            for (String line; (line = reader.readLine()) != null;) {
                lineNumber++;
                if (line.isBlank() || line.startsWith("#") || line.startsWith("track ")) continue;
                String[] f = (version.equals("0.3.11") ? line : line.strip()).split("\t",-1);
                if (f.length < 3 || f[0].isBlank()) throw new IOException("Expected BED chromosome/start/end at line " + lineNumber);
                int start = Integer.parseInt(f[1]), end = Integer.parseInt(f[2]);
                if (start < 0 || end < start) throw new IOException("Invalid zero-based half-open boundaries at BED line " + lineNumber);
                String name = f.length > 3 ? f[3] : "";
                if (version.equals("0.3.11")) name = name.strip();
                targets.computeIfAbsent(f[0],x -> new ArrayList<>()).add(new Region(start,end,name));
            }
        }
        for (var rows : targets.values()) rows.sort(Comparator.comparingInt(Region::start));
        return targets;
    }

    private static final class BedOutput implements AutoCloseable {
        final Path path;
        final BufferedWriter text;
        BedOutput(Path dir, String name) throws IOException {
            path = dir.resolve(name + ".bed.gz");
            text = new BufferedWriter(new OutputStreamWriter(new BlockCompressedOutputStream(path.toFile()), StandardCharsets.UTF_8));
        }
        void line(String value) throws IOException { text.write(value); text.write('\n'); }
        @Override public void close() throws IOException { text.close(); }
        void index() throws IOException { BedCsiIndex.create(path,Path.of(path + ".csi")); }
    }

    private static void compute(Map<String,String> opts, Path scratch, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        Options o = Options.parse(opts);
        Path bam = input(opts,"bam");
        String name = bam.getFileName().toString().toLowerCase(Locale.ROOT);
        boolean cram = name.endsWith(".cram");
        if (!cram && !name.endsWith(".bam")) throw new VarDictFiles.Missing("Supply an indexed BAM or CRAM alignment.");
        if (cram && !opts.containsKey("reference")) throw new VarDictFiles.Missing("CRAM requires the original matching --reference FASTA and its adjacent .fai.");
        Path index = SamFiles.findIndex(bam);
        if (index == null) throw new VarDictFiles.Missing("Restore the matching BAM/CRAM index beside " + bam);
        List<Path> inputs = new ArrayList<>(List.of(bam,VarDictFiles.readable(index,"alignment index")));
        Path bed = opts.containsKey("bed") ? input(opts,"bed") : null;
        if (bed != null) inputs.add(bed);
        Path fasta = opts.containsKey("reference") ? input(opts,"reference") : null;
        if (fasta != null) {
            inputs.add(fasta);
            inputs.add(VarDictFiles.readable(Path.of(fasta+".fai"),"matching .fai index"));
        }
        Map<Path, VarDictFiles.Stamp> stamps = new LinkedHashMap<>();
        Map<String,String> hashes = new LinkedHashMap<>();
        for (Path path : inputs) {
            stamps.put(path,VarDictFiles.Stamp.of(path));
            hashes.put(path.toString(),FollowupSupport.hash(path));
        }
        manifest.put("input_sha256",hashes);
        var beds = bed == null ? Map.<String,List<Region>>of() : readBed(bed,o.version);
        SAMSequenceDictionary ref = new SAMSequenceDictionary();
        if (fasta != null) {
            for (var sequence : FastaIndexes.verified(fasta, Path.of(fasta+".fai"))) {
                ref.addSequence(new SAMSequenceRecord(sequence.getContig(),Math.toIntExact(sequence.getSize())));
            }
        }
        Path results = Files.createDirectory(scratch.resolve("results"));
        boolean byRegion = bed != null || o.window > 0;
        var report = new LinkedHashMap<String,Object>();
        var outputFiles = new ArrayList<BedOutput>();
        try (var local = cram ? new Strelka2Inputs.LocalReference(fasta,ref,Integer.MAX_VALUE) : null) {
            var factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT)
                    .setUseAsyncIo(false).enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS);
            if (cram) factory.referenceSource(local);
            try (SamReader reader = factory.open(SamInputResource.of(bam.toFile()).index(index.toFile()));
                 var perBase = o.perBase ? new BedOutput(results,"per-base") : null;
                 var regions = byRegion ? new BedOutput(results,"regions") : null;
                 var thresholds = o.thresholds.length == 0 ? null : new BedOutput(results,"thresholds")) {
                boolean correctType = cram ? reader.type() == SamReader.Type.CRAM_TYPE
                        : reader.type() == SamReader.Type.BAM_TYPE || reader.type() == SamReader.Type.BAM_CSI_TYPE;
                if (!correctType || !reader.hasIndex()) {
                    throw new IOException("Actual alignment format or random-access index differs from the supplied BAM/CRAM.");
                }
                if (perBase != null) outputFiles.add(perBase);
                if (regions != null) outputFiles.add(regions);
                if (thresholds != null) {
                    outputFiles.add(thresholds);
                    var header = new StringBuilder("#chrom\tstart\tend\tregion");
                    for (int cut : o.thresholds) header.append('\t').append(cut).append('X');
                    thresholds.line(header.toString());
                }
                var dictionary = reader.getFileHeader().getSequenceDictionary();
                if (dictionary.isEmpty()) throw new IOException("Alignment has no reference sequence dictionary.");
                if (o.chrom != null && dictionary.getSequence(o.chrom) == null) throw new IOException("Requested chromosome absent from alignment: " + o.chrom);
                for (String chromosome : beds.keySet()) {
                    if (dictionary.getSequence(chromosome) == null) warnings.add("BED contig absent from the alignment; its intervals were omitted: " + chromosome);
                }
                long totalRecords = 0, countedRecords = 0, totalRegions = 0;
                var stats = new MosdepthCoverage.RegionStats(o.median,o.thresholds);
                for (SAMSequenceRecord seq : dictionary.getSequences()) {
                    String chromosome = seq.getSequenceName();
                    if (o.chrom != null && !chromosome.equals(o.chrom)) continue;
                    var targets = beds.getOrDefault(chromosome,List.of());
                    if (!o.perBase && bed != null && targets.isEmpty()) continue;
                    int length = seq.getSequenceLength();
                    if (length < 1 || length > (1 << 29)) throw new VarDictFiles.Missing("Selected contig falls outside this native CSI coordinate range. Use original mosdepth for " + chromosome);
                    if (fasta != null && (ref.getSequence(chromosome) == null || ref.getSequence(chromosome).getSequenceLength() != length)) {
                        throw new IOException("Supplied FASTA and alignment disagree on " + chromosome);
                    }
                    if (local != null) local.verifyDeclaredMd5(seq, () -> {});
                    var coverage = new MosdepthCoverage(length);
                    boolean touched = false;
                    int last = 0;
                    try (var iter = reader.queryOverlapping(chromosome,1,length)) {
                        while (iter.hasNext()) {
                            if (Thread.currentThread().isInterrupted()) throw new IOException("Coverage interrupted.");
                            var read = iter.next();
                            if (read.getAlignmentStart() < last || !chromosome.equals(read.getReferenceName())) {
                                throw new IOException("Coordinate order or index disagrees with the queried contig: " + chromosome);
                            }
                            last = read.getAlignmentStart(); totalRecords++; touched = true;
                            int flags = read.getFlags();
                            if ((flags & o.exclude) != 0 || (o.include != 0 && (flags & o.include) == 0)
                                    || read.getMappingQuality() < o.mapq) continue;
                            coverage.add(read,o.fast);
                            countedRecords++;
                        }
                    }
                    coverage.finish();
                    if (perBase != null && (touched || o.version.equals("0.3.11"))) {
                        coverage.runs(0,length,(start,end,depth) -> perBase.line(chromosome + "\t" + start + "\t" + end + "\t" + depth));
                    }
                    if (regions != null) {
                        for (Region target : targets) {
                            if (target.end > length) throw new IOException("BED interval exceeds chromosome length: " + chromosome + ":" + target.start + "-" + target.end);
                            outputRegion(chromosome, target, coverage, touched, stats, regions, thresholds, o.thresholds.length);
                            totalRegions++;
                        }
                        if (o.window > 0) {
                            for (long start = 0; start < length; start += o.window) {
                                var target = new Region((int)start,(int)Math.min(length,start + o.window),"");
                                outputRegion(chromosome,target,coverage,touched,stats,regions,thresholds,o.thresholds.length);
                                totalRegions++;
                            }
                        }
                    }
                }
                report.put("records_in_index_queries",totalRecords);
                report.put("records_after_filters",countedRecords);
                report.put("region_rows",totalRegions);
                if (countedRecords == 0) warnings.add("No alignments passed the filters in the selected contigs. Inspect the alignment, index and flag/MAPQ settings.");
            }
        }
        for (BedOutput result : outputFiles) result.index();
        for (Path path : inputs) {
            if (!stamps.get(path).equals(VarDictFiles.Stamp.of(path)) || !hashes.get(path.toString()).equals(FollowupSupport.hash(path))) {
                throw new IOException("Input changed during coverage analysis: " + path);
            }
        }
        report.put("version",o.version);
        report.put("statistic",o.median ? "lower-median" : "mean");
        report.put("excluded_flag_mask",o.exclude);
        report.put("included_any_flag_mask",o.include);
        report.put("minimum_mapq",o.mapq);
        report.put("fast_mode",o.fast);
        report.put("thresholds",Arrays.stream(o.thresholds).boxed().toList());
        report.put("status",warnings.isEmpty() ? "completed" : "completed-with-warnings");
        report.put("warnings",warnings);
        Files.writeString(results.resolve("run.json"),RegenieRuntime.json(report) + "\n");
    }

    private static void outputRegion(String chrom,Region r,MosdepthCoverage coverage,boolean touched,
                                     MosdepthCoverage.RegionStats stats,BedOutput regions,BedOutput thresholds,
                                     int cutoffs) throws IOException {
        double value = stats.evaluate(coverage,r.start,r.end,touched);
        String base = chrom + "\t" + r.start + "\t" + r.end;
        regions.line(base + (r.name.isEmpty() ? "" : "\t" + r.name) + "\t" + format(value));
        if (thresholds != null) {
            var row = new StringBuilder(base).append('\t').append(r.name.isEmpty() ? "unknown" : r.name);
            for (int i=0; i<cutoffs; i++) row.append('\t').append(stats.count(i));
            thresholds.line(row.toString());
        }
    }

    static String format(double value) {
        if (value == Math.rint(value)) return (long)value + ".00";
        return new BigDecimal(value).setScale(2,RoundingMode.HALF_EVEN).toPlainString();
    }
}
