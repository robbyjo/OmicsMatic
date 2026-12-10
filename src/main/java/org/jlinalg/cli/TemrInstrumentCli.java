/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;
import org.jlinalg.genetics.LdClumpCandidate;
import org.jlinalg.genetics.LdClumpExclusion;
import org.jlinalg.genetics.LdClumpOptions;
import org.jlinalg.genetics.PlinkBedLdClumper;

/** Exposure instrument selection described in the application section of P177. */
final class TemrInstrumentCli {
    private static final double LOG10 = Math.log(10);
    private static final double HIT = 5e-8;
    private static final String HELP = """
            temr select-instruments --associations FILE --populations EAS,AFR,AMR,EUR
              --target EAS --bfile TARGET_PREFIX --window-kb N --build GRCh37
              [--scale p|neglog10] --out NEW

            TSV columns: chrom, pos, snp, then the named populations in the given order.
            Group chromosomes and sort by position. Use the same genome build, SNP IDs and
            coordinates as the target PLINK BED/BIM/FAM. NA or . marks a missing P-value.
            Supply original negative log10(P) with --scale neglog10 for extreme probabilities.
            The hit union uses P < 5e-8 in any population. Rank complete hits by the sum of
            unsigned normal quantiles. Clump with target reference LD (retained r2 < 0.01).
            Supply your LD window; the study did not report one. See ranking.tsv, instruments.tsv,
            exclusions.tsv, founder allele counts in reference-qc.tsv and any WARNINGS.md.
            """;
    private TemrInstrumentCli() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("--help", "-h", "help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("associations", "populations", "target",
                    "bfile", "window-kb", "build", "scale", "out"));
            return VariantScoreAnalysis.execute("TEMR", "select-instruments", options, out, err,
                    (dir, manifest, warnings) -> select(options, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See temr select-instruments --help.");
            return 2;
        }
    }

    private record Hit(String chrom, long pos, String snp, int significant, int missing, double sumZ) { }

    private static void select(Map<String,String> options, Path dir, Map<String,Object> manifest,
            List<String> warnings) throws IOException {
        Path input = Path.of(FollowupSupport.required(options, "associations"));
        Path prefix = Path.of(FollowupSupport.required(options, "bfile"));
        List<String> populations = List.of(FollowupSupport.required(options, "populations").split(",", -1));
        String target = FollowupSupport.required(options, "target");
        String build = FollowupSupport.required(options, "build");
        String scale = options.getOrDefault("scale", "p");
        if (populations.size() < 2 || new HashSet<>(populations).size() != populations.size()
                || !populations.contains(target) || populations.stream().anyMatch(p -> p.isBlank()
                || !p.equals(p.strip()) || Set.of("chrom", "pos", "snp").contains(p)))
            throw new IllegalArgumentException("Specify distinct population columns and a target among them");
        if (!Set.of("p", "neglog10").contains(scale))
            throw new IllegalArgumentException("Choose p or neglog10 for --scale");
        int window = Integer.parseInt(FollowupSupport.required(options, "window-kb"));
        var thresholds = new LdClumpOptions(window, Math.nextDown(0.01), 1);
        manifest.put("engine", "native-java");
        manifest.put("build", build);
        manifest.put("populations", populations);
        manifest.put("target", target);
        manifest.put("window_kb", window);
        manifest.put("input_p_scale", scale);
        manifest.put("exposure_p_strictly_below", HIT);
        manifest.put("retained_pair_r2_strictly_below", 0.01);
        manifest.put("associations_sha256", FollowupSupport.hash(input));
        for (String ext : List.of("bed", "bim", "fam")) {
            Path file = Path.of(prefix + "." + ext);
            if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Missing target LD panel file " + file);
            manifest.put("panel_" + ext + "_sha256", FollowupSupport.hash(file));
        }
        var hits = new HashMap<String,Hit>();
        long total = readHits(input, populations, scale, hits);
        var complete = hits.values().stream().filter(h -> h.missing() == 0)
                .sorted(Comparator.comparingDouble(Hit::sumZ).reversed().thenComparing(Hit::snp)).toList();
        Set<String> present = panelMatches(Path.of(prefix + ".bim"), hits);
        var ordered = new ArrayList<LdClumpCandidate>();
        // Ordinal priorities preserve differences even when the combined P underflows.
        for (int i = 0; i < complete.size(); i++) {
            Hit hit = complete.get(i);
            if (present.contains(hit.snp()))
                ordered.add(new LdClumpCandidate(hit.snp(), (i + 1.0) / (complete.size() + 1.0), target));
        }
        var annotated = PlinkBedLdClumper.clumpWithFounderCounts(prefix, ordered, thresholds);
        var clumps = annotated.result();
        Map<String,LdClumpExclusion> excluded = new HashMap<>();
        for (var row : clumps.exclusions()) excluded.put(row.candidate().variantId(), row);
        Set<String> retained = new HashSet<>();
        for (var row : clumps.retained()) retained.add(row.variantId());
        writeResults(dir, hits, complete, present, retained, excluded);
        writeReferenceQc(dir, target, hits, annotated, manifest, warnings);
        manifest.put("variant_rows", total);
        manifest.put("significant_union", hits.size());
        manifest.put("complete_ranked", complete.size());
        manifest.put("instruments", retained.size());
        if (hits.size() > complete.size()) warnings.add((hits.size()-complete.size())
                + " hit variants lack a population P-value. See exclusions.tsv and restore allele-matched exposure statistics.");
        if (complete.size() > ordered.size()) warnings.add((complete.size()-ordered.size())
                + " ranked variants are absent from the target panel. Check genome build, SNP IDs and panel coverage.");
        if (retained.size() < 2) warnings.add("Fewer than two instruments remain. Check the exposure scan and target LD panel before fitting TEMR.");
    }

    private static void writeReferenceQc(Path dir, String target, Map<String,Hit> hits,
            PlinkBedLdClumper.ClumpWithFounderCounts annotated, Map<String,Object> manifest,
            List<String> warnings) throws IOException {
        int mono = 0, uncalled = 0, constantHet = 0, singleHet = 0;
        try (var report = VariantScoreAnalysis.output(dir, "reference-qc.tsv", "snp","chrom","pos","target",
                "founders","called_founders","missing_founders","allele1","allele2","allele1_count",
                "allele2_count","hom_allele1","heterozygous","hom_allele2","polymorphic","ld_reference_status")) {
            for (var lead : annotated.result().retained()) {
                String id = lead.variantId();
                var counts = annotated.counts().get(id);
                if (counts == null) throw new IOException("Missing target reference genotype counts for " + id);
                var hit = hits.get(id);
                String status;
                if (counts.called() == 0) { status = "NO_CALLS"; uncalled++; }
                else if (!counts.polymorphic()) { status = "MONOMORPHIC"; mono++; }
                else if (counts.called() == 1) { status = "SINGLE_CALLED_FOUNDER"; singleHet++; }
                else if (counts.heterozygous() == counts.called()) { status = "CONSTANT_HETEROZYGOUS"; constantHet++; }
                else status = "POLYMORPHIC";
                report.printRecord(id,hit.chrom(),hit.pos(),target,counts.called()+counts.missing(),
                        counts.called(),counts.missing(),counts.allele1(),counts.allele2(),
                        counts.allele1Copies(),counts.allele2Copies(),counts.homozygous1(),
                        counts.heterozygous(),counts.homozygous2(),
                        counts.called() == 0 ? "NA" : Boolean.toString(counts.polymorphic()),status);
            }
        }
        manifest.put("reference_monomorphic",mono);
        manifest.put("reference_no_calls",uncalled);
        manifest.put("reference_constant_heterozygous",constantHet);
        manifest.put("reference_single_called_heterozygote",singleHet);
        manifest.put("reference_allele_count_units","Diploid-coded BED copies among FAM founders");
        if (mono + uncalled + constantHet + singleHet > 0)
            warnings.add("Target reference LD is uninformative for some retained instruments. "
                    + mono + " are monomorphic, " + uncalled + " have no founder calls, "
                    + constantHet + " have only heterozygous founder calls, and " + singleHet
                    + " have a single called heterozygote. Review reference-qc.tsv and check target-panel ancestry, "
                    + "allele frequency, ploidy and call coverage before interpreting these leads as independent.");
    }

    private static void writeResults(Path dir, Map<String,Hit> hits, List<Hit> complete,
            Set<String> present, Set<String> retained, Map<String,LdClumpExclusion> excluded) throws IOException {
        try (var ranks = VariantScoreAnalysis.output(dir, "ranking.tsv", "rank","snp","chrom","pos",
                     "significant_populations","sum_unsigned_z","combined_p","combined_neglog10_p");
             var kept = VariantScoreAnalysis.output(dir, "instruments.tsv", "snp","chrom","pos","rank","combined_neglog10_p");
             var dropped = VariantScoreAnalysis.output(dir, "exclusions.tsv", "snp","reason","index_snp","r2","missing_populations")) {
            for (int i = 0; i < complete.size(); i++) {
                Hit h = complete.get(i);
                double logP = Math.log(2) + Normal.cumulative(h.sumZ(), 0, 1, false, true);
                if (!Double.isFinite(logP)) throw new IOException("Combined log probability outside numeric range for " + h.snp());
                ranks.printRecord(i+1,h.snp(),h.chrom(),h.pos(),h.significant(),h.sumZ(),Math.exp(logP),-logP/LOG10);
                if (retained.contains(h.snp())) kept.printRecord(h.snp(),h.chrom(),h.pos(),i+1,-logP/LOG10);
                else if (!present.contains(h.snp())) dropped.printRecord(h.snp(),"ABSENT_FROM_REFERENCE","NA","NA",0);
                else {
                    var e = excluded.get(h.snp());
                    dropped.printRecord(h.snp(),e.reason(),e.indexVariantId(),e.rSquared(),0);
                }
            }
            for (Hit h : hits.values().stream().filter(x -> x.missing() > 0).sorted(Comparator.comparing(Hit::snp)).toList())
                dropped.printRecord(h.snp(),"INCOMPLETE_POPULATIONS","NA","NA",h.missing());
        }
    }

    private static long readHits(Path file, List<String> populations, String scale, Map<String,Hit> hits) throws IOException {
        List<String> header = new ArrayList<>(List.of("chrom","pos","snp"));
        header.addAll(populations);
        Set<String> visited = new HashSet<>(), locusIds = new HashSet<>();
        String chrom = "";
        long position = 0, total = 0;
        boolean logScale = scale.equals("neglog10");
        double[] values = new double[populations.size()];
        try (BufferedReader in = FollowupSupport.textReader(file)) {
            if (!String.join("\t",header).equals(in.readLine())) throw new IOException("Expected TSV header " + header);
            String line;
            while ((line = in.readLine()) != null) {
                total++;
                String[] fields = line.split("\t",-1);
                if (fields.length != header.size()) throw new IOException("Wrong number of columns on data row " + total);
                String chr = chromosome(fields[0]), id = fields[2];
                long pos = Long.parseLong(fields[1]);
                if (chr.isBlank() || id.isBlank() || pos < 1) throw new IOException("Invalid chromosome, position or SNP on data row " + total);
                if (!chr.equals(chrom)) {
                    if (!visited.add(chr)) throw new IOException("Chromosome rows are not grouped at " + id);
                    chrom = chr;
                    position = 0;
                }
                if (pos < position) throw new IOException("Positions are not sorted at " + id);
                if (pos != position) locusIds.clear();
                position = pos;
                if (!locusIds.add(id)) throw new IOException("Duplicate association for " + id);
                int significant = 0, missing = 0;
                for (int i = 0; i < values.length; i++) {
                    String text = fields[i+3];
                    if (text.equals("NA") || text.equals(".")) { missing++; continue; }
                    double p = Double.parseDouble(text);
                    if (!Double.isFinite(p) || p < 0 || (!logScale && (p > 1 || p == 0)))
                        throw new IOException("Invalid P-value for " + id + ". For rounded zero supply original --scale neglog10");
                    if (logScale ? p > -Math.log10(HIT) : p < HIT) significant++;
                    values[i] = logScale ? -LOG10*p : Math.log(p);
                }
                if (significant == 0) continue;
                double sum = 0;
                if (missing == 0) {
                    for (double logP : values) sum += Normal.quantile(logP-Math.log(2), 0, 1, false, true);
                    if (!Double.isFinite(sum)) throw new IOException("Normal quantile outside numeric range for " + id);
                }
                Hit h = new Hit(chr,pos,id,significant,missing,sum);
                if (hits.putIfAbsent(id,h) != null) throw new IOException("Repeated hit ID at a different locus: " + id);
            }
        }
        return total;
    }

    private static String chromosome(String name) {
        return name.regionMatches(true,0,"chr",0,3) ? name.substring(3) : name;
    }

    private static Set<String> panelMatches(Path bim, Map<String,Hit> hits) throws IOException {
        Set<String> present = new HashSet<>();
        try (BufferedReader in = Files.newBufferedReader(bim)) {
            String line;
            while ((line = in.readLine()) != null) {
                String[] cols = line.strip().split("\\s+");
                if (cols.length != 6) throw new IOException("Expected six PLINK BIM columns");
                Hit h = hits.get(cols[1]);
                if (h == null) continue;
                if (!chromosome(cols[0]).equals(h.chrom()) || Long.parseLong(cols[3]) != h.pos())
                    throw new IOException("Genome coordinate mismatch for target panel SNP " + h.snp());
                if (!present.add(h.snp())) throw new IOException("Duplicate target panel SNP " + h.snp());
            }
        }
        return present;
    }
}
