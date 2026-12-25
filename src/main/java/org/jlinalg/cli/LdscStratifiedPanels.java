/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.xwas.LdscLiability;
import org.jlinalg.xwas.StratifiedLdsc;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Per-trait partitioned Hsq against shared original baseline and target scores. */
final class LdscStratifiedPanels {
    private LdscStratifiedPanels() {}
    static final String HELP = """
            ldsc-tools partitioned --traits TRAITS.tsv --ref-ld BASE,TARGET --w-ld WT --out NEW
              [--overlap-annot true --frqfile FRQ] [--not-m-5-50 true] [--m M1,M2,...]
              [--n-blocks 200] [--intercept-h2 free|NUMBER] [--chisq-max MAX] [--audit-variants yes|no]
            Supply one or more prefixes with >=2 varying LD scores together. For 22 autosomes use
            --ref-ld-chr BASE.@,TARGET.@ --w-ld-chr WT.@ and --frqfile-chr FRQ.@ if needed.
            The tab-separated trait list has trait and file columns. Each GWAS needs SNP, Z and N.
            M defaults to .l2.M_5_50. For overlap supply .annot and matching .frq with SNP IDs.
            LdscReferenceCli with export_panel=true prepares the matching reference prefix.
            Verify the retained panel and supply weights separately. See docs/literature/ldsc-reference-panels.md.
            --not-m-5-50 true uses .l2.M and all annotation rows, without frequency files.
            Read traits.tsv and WARNINGS.md. SKIP3 restore missing files. FAIL2 review input order,
            M and design rank. Retry in a new directory. Only OK traits have coefficient tables.
            With overlap, tau-star.tsv gives standardized conditional effects and two SE definitions.
            See docs/literature/ldsc-stratified-panels.md and docs/literature/ldsc-taustar.md.
            """;
    private static final Set<String> OPTIONS = Set.of("traits", "ref-ld", "ref-ld-chr", "w-ld", "w-ld-chr",
            "overlap-annot", "frqfile", "frqfile-chr", "not-m-5-50", "m", "n-blocks", "intercept-h2",
            "chisq-max", "audit-variants", "out");

    static int run(String[] args, PrintStream out, PrintStream err) {
        return LdscH2Batch.execute(args, out, err, "partitioned", HELP, OPTIONS, LdscStratifiedPanels::analyse);
    }

    private static LdscH2Batch.Counts analyse(Path dir, Map<String,String> opts, Map<String,Object> meta,
                                              List<String> warnings) throws IOException {
        var plan = LdscStratifiedPlan.parse(opts);
        var list = AnalysisFileSupport.input(opts, "traits");
        var prevalences = new LinkedHashMap<String,List<String>>();
        var traits = LdscBatchPlan.readTraits(list.path(), prevalences);
        var inputs = new LdscStratifiedPlan.Inputs();
        var reference = LdscStratifiedReference.load(plan, inputs, meta, warnings);
        var pins = new ArrayList<Pin>();
        pins.add(list);
        meta.put("weighting", "partitioned Hsq, fixed initial weights");
        meta.put("intercept", plan.intercept() == null ? "free" : plan.intercept());
        warnings.add("Use only OK fits. Verify ancestry, QC, LD-score version, M and annotation universe. "
                + "Each GWAS uses its own SNP intersection. Review coverage before comparing traits.");
        if (!plan.overlap())
            warnings.add("Only coefficient allocations are reported. For overlapping categories supply "
                    + "--overlap-annot true, the annotations and matching frequencies in common mode.");
        LdscStratifiedReport.reference(dir, reference);
        int ordinal = 0, ok = 0, skipped = 0, failed = 0;
        try (var status = output(dir, "traits.tsv", "trait", "status", "retained", "reason");
             var estimates = output(dir, "estimates.tsv", "trait", "retained", "h2", "se", "intercept",
                     "intercept_se", "mean_chisq", "lambda_gc", "ratio", "ratio_se", "blocks",
                     "joined", "chisq_max", "outside_panel", "observed_h2", "observed_se", "scale",
                     "factor", "directory")) {
            for (var entry : traits.entrySet()) {
                String id = entry.getKey();
                String folder = "trait-" + (++ordinal);
                Model model;
                try {
                    var pin = Pin.read(entry.getValue());
                    pins.add(pin);
                    var data = LdscBatchTables.trait(pin.path(), reference.panel(), false);
                    pin.check();
                    model = fit(plan, reference, data, prevalences.get(id));
                } catch (IOException | IllegalArgumentException | ArithmeticException ex) {
                    boolean missing = LdscH2Batch.missing(ex);
                    if (missing) skipped++; else failed++;
                    String state = missing ? "SKIP3" : "FAIL2";
                    String message = LdscH2Batch.message(ex);
                    warnings.add(state + ". " + id + ". " + message);
                    status.printRecord(id, state, "NA", message);
                    continue;
                }
                // Publication errors invalidate all staged results, even for an individual trait.
                LdscStratifiedReport.write(dir, folder, id, reference, model, estimates, warnings);
                status.printRecord(id, "OK", model.fit().rows(), "");
                ok++;
            }
        }
        var hashes = new LinkedHashMap<String,String>();
        for (var pin : pins) {
            pin.check();
            hashes.put(pin.path().toString(), pin.sha256());
        }
        meta.put("input_sha256", hashes);
        inputs.verify(meta);
        return new LdscH2Batch.Counts(ok, skipped, failed);
    }

    record Model(StratifiedLdsc.Result fit, StratifiedLdsc.Overlap overlap, int joined, int outside,
                 double maximum, String[] retained, LdscLiability.Estimate estimate, String scale, double factor) {}

    private static Model fit(LdscStratifiedPlan plan, LdscStratifiedReference ref, LdscBatchTables.Trait trait,
                             List<String> prevalence) throws IOException {
        var scale = LdscLiability.quantitative();
        boolean binary = prevalence != null && !prevalence.equals(List.of("NA", "NA"));
        if (binary) scale = LdscLiability.binary(LdscBatchPlan.finite(prevalence.get(0), "sample_prevalence"),
                LdscBatchPlan.finite(prevalence.get(1), "population_prevalence"));
        int joined = 0, size = trait.z().length, n = 0;
        double maxN = 0;
        for (int i = 0; i < size; i++) if (trait.alleles()[i] != 0) {
            double z = trait.z()[i], chi = z * z;
            if (!Double.isFinite(chi) || chi == 0 && z != 0)
                throw new IOException("Z squared exceeds range at " + ref.panel().snps()[i]);
            joined++;
            maxN = Math.max(maxN, trait.n()[i]);
        }
        double maximum = plan.max() == null ? Math.max(80, .001 * maxN) : plan.max();
        int blocks = Math.min(plan.blocks(), joined);
        for (int i = 0; i < size; i++)
            if (trait.alleles()[i] != 0 && trait.z()[i] * trait.z()[i] < maximum) n++;
        if (n < blocks || blocks < 2 || n <= ref.names().size() + (plan.intercept() == null ? 1 : 0))
            throw new IOException("Insufficient rows after the LD join and chi-square filter. Joined " + joined
                    + ", retained " + n + ", blocks " + blocks + ". Review overlap, cutoff and --n-blocks");
        double[] y = new double[n], weights = new double[n], ns = new double[n];
        double[][] scores = new double[n][];
        String[] ids = plan.audit() ? new String[n] : null;
        int row = 0;
        for (int i = 0; i < size; i++) {
            double chi = trait.z()[i] * trait.z()[i];
            if (trait.alleles()[i] == 0 || chi >= maximum) continue;
            scores[row] = ref.ld()[i];
            weights[row] = ref.panel().weights()[i];
            y[row] = chi;
            ns[row] = trait.n()[i];
            if (ids != null) ids[row] = ref.panel().snps()[i];
            row++;
        }
        var fit = StratifiedLdsc.fitPanels(y, scores, weights, ns, ref.counts(), blocks, plan.intercept());
        var a = ref.annotations();
        StratifiedLdsc.Overlap summary = a == null ? null : a.binary()
                ? StratifiedLdsc.overlap(fit, a.products(), a.universe())
                : StratifiedLdsc.overlapProducts(fit, a.products(), a.universe());
        return new Model(fit, summary, joined, trait.outside(), maximum, ids,
                scale.heritability(fit.totalH2(), fit.totalStandardError()), binary ? "liability" : "observed", scale.factor());
    }
}
