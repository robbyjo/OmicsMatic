/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;
import static org.jlinalg.cli.FollowupSupport.*;

/** Two passes over ordered exome shards with separate paper and released-code policies. */
final class BcfExomeQc {
    private final Map<Path,String> hashes = new LinkedHashMap<>();
    private final List<Path> shards = new ArrayList<>();
    private final Set<String> contigs = new LinkedHashSet<>();
    private final Set<String> duplicates = new HashSet<>();
    private final BcfExomeHwe hwe = new BcfExomeHwe();
    private final String build;
    private final boolean paper, totalDepth;
    private List<String> names;
    private int[] eligible, retained;
    private long[] missing;
    private boolean[] masks;
    private long denominator, rows, partial, unknownDepth;
    private int withdrawals;

    static int run(Map<String,String> o, PrintStream out, PrintStream err) throws Exception {
        if (!"1.10.2".equals(o.get("version")) || o.containsKey("executable") || o.containsKey("timeout"))
            throw new IOException("Native exome QC requires --version 1.10.2 without --executable or --timeout.");
        transaction(o,"bcftools-exome-qc",(dir,manifest) -> {
            var qc = new BcfExomeQc(o);
            qc.firstPass(required(o,"withdrawals"));
            qc.write(dir,manifest,err);
        });
        out.println("Exome QC completed. Inspect WARNINGS.md and sample and site decisions in "+o.get("out"));
        return 0;
    }

    private BcfExomeQc(Map<String,String> o) throws IOException {
        build = required(o,"build");
        paper = switch (required(o,"policy")) {
            case "p154-paper" -> true;
            case "deeprvat-1.0.0" -> false;
            default -> throw new IOException("Choose --policy p154-paper or deeprvat-1.0.0.");
        };
        if (!paper && o.containsKey("balance")) throw new IOException("The released code fixes the balance denominator.");
        totalDepth = paper && switch (required(o,"balance")) {
            case "alt-total" -> true;
            case "alt-ref" -> false;
            default -> throw new IOException("Choose --balance alt-total or alt-ref.");
        };
        if (o.containsKey("input") == o.containsKey("inputs")) throw new IOException("Use --input or --inputs exactly once.");
        if (o.containsKey("input")) shards.add(track(Path.of(required(o,"input"))));
        else {
            Path paths = track(Path.of(required(o,"inputs")));
            for (String line : Files.readAllLines(paths)) {
                if (line.isBlank()) throw new IOException("Blank entry in --inputs.");
                shards.add(track(paths.getParent().resolve(line)));
            }
            if (shards.isEmpty()) throw new IOException("Empty list of VCF shards.");
        }
    }

    private Path track(Path path) throws IOException {
        Path f = path.toRealPath();
        if (!Files.isRegularFile(f) || hashes.containsKey(f)) throw new IOException("Use distinct regular input files.");
        hashes.put(f,hash(f));
        return f;
    }

    private void roster(List<String> samples, String option) throws IOException {
        names = samples;
        Set<String> excluded = new HashSet<>();
        if (!option.equals("none")) {
            Path path = track(Path.of(option));
            for (String id : Files.readAllLines(path)) if (id.isBlank() || !excluded.add(id))
                throw new IOException("Use one unique, nonblank sample ID per withdrawal line.");
            if (excluded.isEmpty() || !new HashSet<>(samples).containsAll(excluded))
                throw new IOException("Verify the withdrawal roster. Use none only for an already eligible cohort.");
        }
        withdrawals = excluded.size();
        eligible = IntStream.range(0,names.size()).filter(i -> !excluded.contains(names.get(i))).toArray();
        if (eligible.length == 0) throw new IOException("No eligible samples remain.");
        missing = new long[names.size()];
        masks = new boolean[names.size()];
    }

    private static String key(BcfExomeVcf v) {
        return v.chrom+":"+v.pos+":"+v.ref+":"+v.alt;
    }

    private void firstPass(String withdrawal) throws IOException {
        int chr = 0, pos = -1;
        boolean prefix = false;
        Set<String> atPosition = new HashSet<>();
        for (Path path : shards) try (var v = new BcfExomeVcf(path,build)) {
            if (names == null) roster(v.samples,withdrawal);
            if (!names.equals(v.samples)) throw new IOException("Sample membership or order differs across shards.");
            while (v.next()) {
                boolean withChr = v.chrom.startsWith("chr");
                int next = Integer.parseInt(withChr ? v.chrom.substring(3) : v.chrom);
                if (next < chr || next == chr && v.pos < pos || chr != 0 && prefix != withChr)
                    throw new IOException("Use numeric autosome order, sorted positions and one contig naming scheme across shards.");
                if (next != chr || pos != v.pos) atPosition.clear();
                if (!atPosition.add(key(v))) {
                    if (paper) throw new IOException("Resolve duplicate variant keys before applying the paper policy.");
                    duplicates.add(key(v));
                }
                chr = next;
                pos = v.pos;
                prefix = withChr;
                contigs.add(v.chrom);
                rows++;
                boolean any = false;
                for (int i : eligible) {
                    String gt = v.gt[i];
                    boolean incomplete = gt.contains(".");
                    if (incomplete && (gt.contains("0") || gt.contains("1"))) partial++;
                    if (!incomplete) {
                        any = true;
                        if (v.dp[i] < 0) unknownDepth++;
                    } else if (!paper) missing[i]++;
                }
                // The released sample statistics use all normalized records with a called genotype.
                // The paper policy measures missingness on initially passing, depth-masked sites.
                if (paper) {
                    Decision d = decide(v);
                    if (d.reasons().isEmpty()) {
                        denominator++;
                        for (int i : eligible) if (masks[i] || v.gt[i].contains(".")) missing[i]++;
                    }
                } else if (any) denominator++;
            }
        }
        if (rows == 0) throw new IOException("No variant records in the supplied cohort.");
        retained = Arrays.stream(eligible).filter(i -> denominator > 0 &&
                (paper ? 10L*missing[i] <= denominator : 10L*missing[i] < denominator)).toArray();
    }

    record Decision(int total, int missing, int rr, int het, int aa,
                    double hwe, int masks, boolean balanced, String reasons) {}

    private boolean balance(BcfExomeVcf v, int i) {
        int a = v.altDepth[i], r = v.refDepth[i];
        if (a < 0 || r < 0) return false;
        // Positive ALT over zero REF is infinite in BCFtools. Zero over zero never passes.
        if (!paper) return (float)((double)a / r) > (v.snp ? 0.15f : 0.20f);
        long divisor = totalDepth ? (long)a+r : r;
        return 100L*a > (v.snp ? 15L : 10L)*divisor;
    }

    private Decision decide(BcfExomeVcf v) {
        int rr=0, het=0, aa=0, depthMasks=0, siteMissing=0;
        boolean balanced = false;
        for (int i : eligible) {
            String gt = v.gt[i];
            masks[i] = false;
            if (gt.contains(".")) {
                // 1.10.2 F_MISSING checks the raw encoded zero. A phased missing
                // second allele is encoded as one. +smpl-stats counts either.
                if (paper || gt.charAt(0) == '.' || gt.charAt(1) == '/') siteMissing++;
                continue;
            }
            int dosage = gt.charAt(0)+gt.charAt(2)-2*'0';
            if (v.dp[i] < (v.snp ? 7 : 10) && (paper || dosage > 0 && v.dp[i] >= 0)) {
                masks[i] = true;
                depthMasks++;
                if (paper) { siteMissing++; continue; }
            }
            switch (dosage) {
                case 0 -> rr++;
                case 1 -> { het++; balanced |= balance(v,i); }
                case 2 -> aa++;
                default -> throw new IllegalArgumentException("Expected a diploid biallelic call.");
            }
        }
        balanced |= paper ? aa > 0 : het == 0;
        double p = hwe.test(rr,het,aa);
        var reasons = new StringJoiner(",");
        if (!duplicates.isEmpty() && duplicates.contains(key(v))) reasons.add("DUPLICATE");
        if (!balanced) reasons.add("BALANCE");
        if (paper ? siteMissing*10L >= eligible.length : (float)((double)siteMissing/eligible.length) >= 0.1f)
            reasons.add("SITE_MISSING");
        if (p <= 1e-15f) reasons.add("HWE");
        if (rr+het+aa == 0) reasons.add("NO_CALLS");
        return new Decision(eligible.length,siteMissing,rr,het,aa,p,depthMasks,balanced,reasons.toString());
    }

    private void writeSamples(Path dir) throws IOException {
        try (var report = Files.newBufferedWriter(dir.resolve("samples.tsv"))) {
            report.write("sample\tmissing\tdenominator\tmissing_fraction\tstatus\n");
            for (int i : eligible) {
                String rate = denominator == 0 ? "NA" : Double.toString((double)missing[i]/denominator);
                String status = Arrays.binarySearch(retained,i) >= 0 ? "PASS" : "FAIL";
                report.write(names.get(i)+"\t"+missing[i]+"\t"+denominator+"\t"+rate+"\t"+status+"\n");
            }
        }
    }

    private void write(Path dir, Map<String,Object> manifest, PrintStream err) throws IOException {
        writeSamples(dir);
        Path gz = dir.resolve("variants.vcf.gz");
        long n = 0, coverageFailures = 0;
        BcfExomeOutput output;
        try (var sites = BcfExomeOutput.compressed(dir.resolve("sites.tsv.gz"));
             var excluded = BcfExomeOutput.compressed(dir.resolve("excluded-calls.tsv.gz"));
             var vcf = new BlockCompressedOutputStream(Files.newOutputStream(gz),gz)) {
            output = new BcfExomeOutput(sites,excluded,vcf,names,retained,build,contigs);
            for (Path path : shards) try (var v = new BcfExomeVcf(path,build)) {
                if (!v.samples.equals(names)) throw new IOException("Sample roster changed during QC.");
                while (v.next()) {
                    n++;
                    Decision d = decide(v);
                    int covered = 0;
                    for (int i : retained) if (v.dp[i] >= 10) covered++;
                    boolean coverage = retained.length > 0 && 10L*covered >= 9L*retained.length;
                    if (!coverage) coverageFailures++;
                    for (int i : eligible) if (masks[i]) output.mask(v,i);
                    String reason = d.reasons();
                    if (retained.length == 0 || paper && !coverage)
                        reason += (reason.isEmpty() ? "" : ",")+(retained.length == 0 ? "NO_SAMPLES" : "COVERAGE");
                    output.audit(v,d,reason,covered,coverage);
                    if (reason.isEmpty()) output.variant(v,masks);
                }
            }
            output.finish(dir);
        }
        if (rows != n) throw new IOException("Row count changed during QC.");
        RegenieRuntime.verify(hashes);
        var inputs = new LinkedHashMap<String,String>();
        hashes.forEach((p,h) -> inputs.put(p.toString(),h));
        manifest.put("input_sha256",inputs);
        manifest.put("withdrawals_removed",withdrawals);
        manifest.put("eligible_samples",eligible.length);
        manifest.put("sample_denominator",denominator);
        manifest.put("retained_samples",retained.length);
        manifest.put("input_rows",rows);
        manifest.put("duplicate_keys",duplicates.size());
        manifest.put("partial_calls",partial);
        manifest.put("missing_depth_calls",unknownDepth);
        manifest.put("depth_masks",output.masked);
        manifest.put("coverage_failures",coverageFailures);
        manifest.put("coverage_enforced",paper);
        manifest.put("passing_sites",output.passed);
        boolean usable = output.passed > 0;
        manifest.put("analysis_status",usable ? "completed-with-warnings" : "empty-after-qc");
        manifest.put("result_admitted",usable);
        String message = (usable ? "" : "**NO USABLE SITES.** Check sample exclusions, genotype fields and thresholds. Do not analyze the empty VCF.\n\n")
                + (paper ? "**Article policy.** This is an interpretation. Confirm the chosen balance denominator and QC order. "
                  +"Missing DP masks called genotypes. The final 90% coverage test is applied after sample exclusions."
                  : "**Released code policy.** Indel balance exceeds 20% of REF. Sample missingness of exactly 10% fails. "
                  +"Low-depth nonreference calls are masked after raw site and sample tests. Missing DP does not trigger that mask. "
                  +"The final coverage test is diagnostic only. Use p154-paper if the published coverage criterion is required.")
                + "\n\nVerify the declared assembly, withdrawal roster and normalized, split autosomal input. "
                + "Keep all outputs private. Review samples.tsv, sites.tsv.gz and excluded-calls.tsv.gz. "
                + "The indexed VCF contains only GT, DP and AD with refreshed AC and AN. Original QUAL, INFO and other fields are omitted. "
                + "Site counts precede sample exclusions. Partial calls become missing. No missing calls are imputed as reference.\n"
                + "\nObserved "+partial+" partial calls and "+unknownDepth+" complete calls without DP. "
                + "Retained "+retained.length+" of "+eligible.length+" eligible samples and "+output.passed+" of "+rows+" sites.\n";
        Files.writeString(dir.resolve("WARNINGS.md"),message);
        err.print(message);
    }
}
