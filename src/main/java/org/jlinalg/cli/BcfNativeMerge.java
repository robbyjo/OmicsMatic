/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.BinningIndexContent;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import htsjdk.tribble.Feature;
import htsjdk.tribble.index.tabix.TabixFormat;
import htsjdk.tribble.index.tabix.TabixIndex;
import htsjdk.tribble.index.tabix.TabixIndexCreator;
import htsjdk.tribble.util.LittleEndianOutputStream;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.jlinalg.cli.FollowupSupport.*;
import org.jlinalg.cli.BcfMergeVcf.Key;
import org.jlinalg.cli.BcfMergeVcf.Row;

/** Streaming human GT cohort merge. Never dispatches an external process. */
final class BcfNativeMerge implements AutoCloseable {
    private record Span(String getContig, int getStart, int getEnd) implements Feature {}
    private final List<BcfMergeVcf> opened = new ArrayList<>(), cohorts = new ArrayList<>();
    private final List<String> samples = new ArrayList<>();
    private final Map<String,Integer> lengths = new HashMap<>();
    private final Map<Path,String> hashes = new LinkedHashMap<>();
    private final TabixIndexCreator index = new TabixIndexCreator(TabixFormat.VCF);
    private Map<String,Integer> ranks;
    private BcfMergeVcf panel;
    private BcfMergeMetrics metrics;
    private String build;
    private boolean shared;
    private long sites, absent, different, remapped, hits, unmatched;

    static int run(Map<String,String> o, PrintStream out, PrintStream err) throws Exception {
        if (!"1.9".equals(o.get("version")) || o.containsKey("executable") || o.containsKey("timeout"))
            throw new IOException("Native GT analysis requires --version 1.9 without --executable or --timeout.");
        transaction(o, "bcftools-native-" + o.get("method"), (dir, manifest) -> {
            try (var job = new BcfNativeMerge()) {
                job.open(o);
                job.write(dir, o);
                job.report(dir, manifest, err);
            }
        });
        out.println("Native genotype analysis completed. Review WARNINGS.md and the two count tables in " + o.get("out"));
        return 0;
    }

    private Path track(Path path) throws IOException {
        Path p = path.toRealPath();
        if (!Files.isRegularFile(p) || hashes.containsKey(p))
            throw new IOException("Supply distinct regular files for all inputs.");
        hashes.put(p, hash(p));
        return p;
    }

    private void open(Map<String,String> o) throws IOException {
        build = required(o,"build");
        if (!Set.of("GRCh37","GRCh38").contains(build)) throw new IOException("Declare --build GRCh37 or GRCh38.");
        String mode = o.getOrDefault("sites","union");
        if (!Set.of("union","exact-shared").contains(mode)) throw new IOException("Choose union or exact-shared.");
        shared = mode.equals("exact-shared");
        var seen = new HashSet<String>();
        boolean single = o.get("method").equals("summarize");
        Path list = single ? null : track(Path.of(required(o,"inputs")));
        List<String> paths = single ? List.of(required(o,"input")) : Files.readAllLines(list);
        Set<String> dictionary = new HashSet<>();
        for (String line : paths) {
            if (line.isBlank()) throw new IOException("Remove blank paths from --inputs.");
            Path p = track(single ? Path.of(line) : list.getParent().resolve(line));
            var source = new BcfMergeVcf(p,false,lengths,build);
            opened.add(source);
            cohorts.add(source);
            dictionary.addAll(source.contigs);
            for (String sample : source.samples) {
                if (!seen.add(sample)) throw new IOException("Duplicate sample. Supply disjoint cohorts.");
                samples.add(sample);
            }
        }
        if (!single && cohorts.size() < 2) throw new IOException("Supply at least two cohorts.");
        if (o.containsKey("dbsnp") || o.containsKey("dbsnp-release")) {
            if (!required(o,"dbsnp-release").matches("[1-9][0-9]*"))
                throw new IOException("Provide the numeric --dbsnp-release.");
            panel = new BcfMergeVcf(track(Path.of(required(o,"dbsnp"))),true,lengths,build);
            opened.add(panel);
            if (Collections.disjoint(dictionary,panel.contigs))
                throw new IOException("No common dbSNP contig. Check the assembly and chromosome names.");
        }
        for (String c : dictionary) if (c.startsWith("chr") && dictionary.contains(c.substring(3)))
            throw new IOException("Mixed chromosome aliases. Use one naming scheme.");
        ranks = BcfMergeVcf.ranks(opened);
        for (var src : opened) src.advance(ranks,lengths);
        metrics = new BcfMergeMetrics(samples);
    }

    private String header(Map<String,String> o) {
        StringBuilder b = new StringBuilder("##fileformat=VCFv4.2\n##source=OmicsMatic-native-GT\n##reference=")
                .append(build).append('\n');
        for (String name : ranks.keySet()) {
            if (cohorts.stream().noneMatch(c -> c.contigs.contains(name))) continue;
            b.append("##contig=<ID=").append(name);
            if (lengths.containsKey(name)) b.append(",length=").append(lengths.get(name));
            b.append(">\n");
        }
        b.append("##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Observed alternate allele counts\">\n")
         .append("##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Number of observed alleles\">\n");
        if (panel != null) b.append("##INFO=<ID=DBSNP,Number=A,Type=String,Description=\"Exact allele rs IDs from dbSNP ")
                .append(o.get("dbsnp-release")).append(" separated by pipes\">\n");
        b.append("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n")
         .append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t");
        return b.append(String.join("\t",samples)).append('\n').toString();
    }

    private void write(Path dir, Map<String,String> o) throws IOException {
        Path gz = dir.resolve("variants.vcf.gz");
        TabixIndex tbi;
        try (var bg = new BlockCompressedOutputStream(Files.newOutputStream(gz),gz)) {
            bg.write(header(o).getBytes(UTF_8));
            while (true) {
                Row first = null;
                for (var c : cohorts) if (c.row != null && (first == null || c.row.key().compareTo(first.key()) < 0))
                    first = c.row;
                if (first == null) break;
                Key key = first.key();
                List<Row> rows = new ArrayList<>(cohorts.size());
                for (var c : cohorts) rows.add(c.row != null && c.row.key().equals(key) ? c.row : null);
                if (shared && rows.contains(null)) absent++;
                else if (shared && !sameAlleles(rows)) different++;
                else emit(bg,first,rows);
                for (int i=0; i<rows.size(); i++) if (rows.get(i) != null) cohorts.get(i).advance(ranks,lengths);
            }
            // Reject malformed or duplicate annotations even after the final cohort site.
            while (panel != null && panel.row != null) annotations(panel.row.key());
            bg.flush();
            tbi = sites == 0 ? new TabixIndex(TabixFormat.VCF,List.of(),new BinningIndexContent[0])
                    : (TabixIndex)index.finalizeIndex(bg.getFilePointer());
        }
        Path tbiFile = dir.resolve("variants.vcf.gz.tbi");
        try (var stream = new LittleEndianOutputStream(new BlockCompressedOutputStream(Files.newOutputStream(tbiFile),tbiFile))) {
            tbi.write(stream);
        }
        Files.writeString(dir.resolve("variant-count.txt"), sites + "\n");
        metrics.write(dir);
    }

    private static boolean sameAlleles(List<Row> rows) {
        Row first = rows.get(0);
        var alleles = Set.copyOf(first.alts());
        for (Row r : rows) if (!r.ref().equals(first.ref()) || !Set.copyOf(r.alts()).equals(alleles)) return false;
        return true;
    }

    private Map<String,String> annotations(Key key) throws IOException {
        Map<String,String> matches = new HashMap<>();
        while (panel.row != null && panel.row.key().compareTo(key) <= 0) {
            Key current = panel.row.key();
            var ids = current.equals(key) ? matches : new HashMap<String,String>();
            do {
                Row r = panel.row;
                for (String alt : r.alts()) if (ids.put(r.ref()+":"+alt, r.id().replace(';','|')) != null)
                    throw new IOException("Ambiguous duplicate dbSNP allele. Resolve it in the annotation VCF.");
                panel.advance(ranks,lengths);
            } while (panel.row != null && panel.row.key().equals(current));
        }
        return matches;
    }

    private void emit(BlockCompressedOutputStream bg, Row first, List<Row> rows) throws IOException {
        String ref = first.ref(), qual = ".", filter = ".";
        var ids = new LinkedHashSet<String>();
        var indexes = new LinkedHashMap<String,Integer>();
        boolean snv = false, indel = false;
        int ploidy = 1;
        for (Row r : rows) if (r != null) {
            if (!ref.equals(r.ref())) throw new IOException("Incompatible REF at "+r.chrom()+":"+r.key().pos()
                    +". Normalize inputs against the same build or choose upstream.");
            if (!r.id().equals(".")) Collections.addAll(ids,r.id().split(";"));
            if (!r.qual().equals(".") && (qual.equals(".") || Double.parseDouble(r.qual()) > Double.parseDouble(qual)))
                qual = r.qual();
            if (r.filter().equals("PASS")) filter = "PASS";
            for (String alt : r.alts()) {
                indexes.putIfAbsent(alt,indexes.size()+1);
                if (alt.length() == ref.length()) snv = true;
                else indel = true;
            }
            if (ploidy == 1) for (String gt : r.calls()) if (BcfMergeVcf.separator(gt) >= 0) { ploidy = 2; break; }
        }
        if (snv && indel && !rows.stream().filter(Objects::nonNull).allMatch(r -> Set.copyOf(first.alts()).equals(Set.copyOf(r.alts()))))
            throw new IOException("Mixed SNV/indel groups at the same position. Use the upstream engine.");
        List<String> alts = List.copyOf(indexes.keySet());
        int[] counts = new int[alts.size()+1];
        var gts = new ArrayList<String>(samples.size());
        for (int i=0; i<rows.size(); i++) {
            Row r = rows.get(i);
            if (r == null) {
                gts.addAll(Collections.nCopies(cohorts.get(i).samples.size(),ploidy == 1 ? "." : "./."));
                continue;
            }
            int[] map = new int[r.alts().size()+1];
            boolean changed = false;
            for (int a=1; a<map.length; a++) {
                map[a] = indexes.get(r.alts().get(a-1));
                changed |= map[a] != a;
            }
            if (changed) remapped++;
            for (String gt : r.calls()) {
                int sep = BcfMergeVcf.separator(gt);
                String value = allele(gt,0,sep < 0 ? gt.length() : sep,map,counts);
                if (sep >= 0) value += gt.charAt(sep) + allele(gt,sep+1,gt.length(),map,counts);
                gts.add(value);
            }
        }
        var ac = new StringJoiner(",");
        for (int j=1; j<counts.length; j++) ac.add(Integer.toString(counts[j]));
        String info = "AC="+ac+";AN="+Arrays.stream(counts).sum();
        if (panel != null) {
            var matched = annotations(first.key());
            var values = new StringJoiner(",");
            for (String alt : alts) {
                String id = matched.get(ref+":"+alt);
                if (id == null) unmatched++; else hits++;
                values.add(id == null ? "." : id);
            }
            info += ";DBSNP="+values;
        }
        int pos = first.key().pos();
        index.addFeature(new Span(first.chrom(),pos,pos+ref.length()-1),bg.getFilePointer());
        String line = String.join("\t",first.chrom(),Integer.toString(pos),ids.isEmpty() ? "." : String.join(";",ids),
                ref,String.join(",",alts),qual,filter,info,"GT",String.join("\t",gts));
        bg.write((line+"\n").getBytes(UTF_8));
        metrics.add(ref,alts,gts);
        sites++;
    }

    private static String allele(String gt, int from, int to, int[] map, int[] counts) {
        if (gt.charAt(from) == '.') return ".";
        int idx = map[Integer.parseInt(gt,from,to,10)];
        counts[idx]++;
        return Integer.toString(idx);
    }

    private void report(Path dir, Map<String,Object> manifest, PrintStream err) throws IOException {
        RegenieRuntime.verify(hashes);
        var inputs = new LinkedHashMap<String,String>();
        hashes.forEach((p,h) -> inputs.put(p.toString(),h));
        manifest.put("input_sha256",inputs);
        manifest.put("cohort_count",cohorts.size());
        manifest.put("sample_count",samples.size());
        manifest.put("input_rows",cohorts.stream().map(c -> c.records).toList());
        manifest.put("sites_written",sites);
        manifest.put("excluded_absent",absent);
        manifest.put("excluded_alleles",different);
        manifest.put("allele_remapped_records",remapped);
        long projected = cohorts.stream().mapToLong(c -> c.projected).sum();
        manifest.put("projected_records",projected);
        String warning = "**GT projection only.** Check the declared "+build+" build, contigs and normalized alleles. "
                +"Original INFO and non-GT FORMAT values were omitted from "+projected+" records. "
                +"Use the upstream engine if those fields are needed. Missing cohort genotypes stay missing.\n\n"
                +"Keep individual calls, paths and heterozygosity results private. Use called diploids for the denominator. "
                +"A partial genotype can still establish an observed nonreference site.\n";
        if (shared) warning += "\nExcluded "+absent+" coordinates missing from a cohort and "+different
                +" with differing alleles. Inspect coverage and allele ordering before PCA.\n";
        if (sites == 0) warning += "\n**No output variants.** Check contigs, coverage and allele normalization before proceeding.\n";
        if (panel != null) {
            manifest.put("dbsnp_hits",hits);
            manifest.put("dbsnp_unmatched",unmatched);
            warning += "\nExact dbSNP matches "+hits+", unmatched alleles "+unmatched
                    +". Confirm the panel release. A missing rs ID does not establish novelty.\n";
        }
        Files.writeString(dir.resolve("WARNINGS.md"),warning);
        err.print(warning);
        manifest.put("analysis_status","completed-with-warnings");
        manifest.put("result_admitted",true);
    }

    public void close() throws IOException {
        IOException first = null;
        for (var in : opened) try { in.close(); } catch (IOException e) {
            if (first == null) first = e; else first.addSuppressed(e);
        }
        if (first != null) throw first;
    }
}
