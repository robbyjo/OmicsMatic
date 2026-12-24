/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.required;

/** One autosomal ALT dosage vector at a time, with a complete-case mask per comparison. */
final class PlinkNativeDosage {
    private PlinkNativeDosage() {}

    static void run(Map<String,String> o, Path cohort, Path genotypes, Path sample, boolean p107,
                    Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        String model = required(o,"model");
        if (!Set.of("linear","logistic","firth","firth-fallback").contains(model))
            throw new IOException("Choose linear, logistic, firth or firth-fallback");
        boolean vcf = o.containsKey("vcf");
        String field = required(o, vcf ? "dosage" : "ref-mode");
        String coding = required(o,"binary-coding"), columns = required(o,"covariates");
        if (p107 && (!vcf || !"firth-fallback".equals(model) || "none".equals(columns)))
            throw new IOException("P107 requires a VCF with INFO/R2, --model firth-fallback and declared covariates");
        manifest.put("engine","java");
        manifest.put("model",model);
        manifest.put("profile",p107 ? "p107" : "standard");
        manifest.put("binary_coding",coding);
        manifest.put("effect_allele","ALT (omit-ref)");
        manifest.put("genotypes",(vcf ? "VCF " : "BGEN ") + field);
        List<String> samples = vcf ? PlinkDsVcf.samples(genotypes, field) : List.of();
        var ids = vcf ? samples.stream().map(s -> new PlinkGlmInputs.Id("0",s)).toList()
                      : PlinkDsBgen.samples(genotypes, sample, field);
        manifest.put("samples",ids.size());
        var panels = new ArrayList<PlinkStrata.Panel>();
        boolean contrasts = o.containsKey("contrasts");
        Map<String,List<PlinkStrata.Row>> groups = Map.of();
        if (contrasts) {
            var cov = PlinkGlmInputs.covariates(columns);
            var names = PlinkContrasts.names(required(o,"contrasts"),cov);
            groups = PlinkContrasts.read(cohort,ids,names,cov,coding,required(o,"missing"));
            for (String name : names) panels.add(PlinkContrasts.panel(name,groups.get(name),cov.size(),false));
            PlinkContrasts.audit(dir,ids.size(),groups,panels,manifest,warnings);
            manifest.put("covariate_columns",cov);
        } else {
            panels.add(PlinkDosageCohort.nativePanel(ids,cohort,dir,model,coding,columns,warnings));
            manifest.put("covariate_columns","none".equals(columns) ? List.of() : List.of(columns.split(",")));
        }

        var summary = new LinkedHashMap<String,Object>();
        manifest.put("comparisons",summary);
        var counts = new ArrayList<Counts>();
        try (var result = Files.newBufferedWriter(dir.resolve("results.tsv"));
             var ledger = Files.newBufferedWriter(dir.resolve("variant-ledger.tsv"))) {
            String prefix = contrasts ? "stratum\t" : "";
            result.write(prefix + "ID\tREF\tALT\tA1\tA1_FREQ\tOBS_CT\tBETA\tSE\tP\tFIRTH\tSTATUS\n");
            ledger.write(prefix + "CHROM\tPOS\tID\tR2\tOBS_CT\tALT_COUNT\tMAC\tCASE_CT\tCASE_ALT_COUNT"
                    + "\tCONTROL_CT\tCONTROL_ALT_COUNT\tZERO_CLASS_ALLELE\tMETHOD\tNEG_LOG10_P\tSTATUS\n");
            int index = 0;
            for (var panel : panels) {
                var entry = new LinkedHashMap<String,Object>();
                summary.put(panel.group(),entry);
                entry.put("included",panel.complete().size());
                if (!model.equals("linear"))
                    entry.put("cases",panel.complete().stream().filter(r -> r.y() == 1).count());
                if (contrasts) {
                    String folder = "contrast-" + (++index);
                    entry.put("directory",folder);
                    PlinkDosageCohort.writePanel(Files.createDirectory(dir.resolve(folder)),ids,panel,groups.get(panel.group()));
                }
                counts.add(new Counts(panel,entry,contrasts ? panel.group() + "\t" : ""));
            }
            PlinkDsVcf.Sink sink = (chrom,pos,id,ref,alt,r2,dosage) -> {
                for (var count : counts)
                    count.test(model,p107,chrom,pos,id,ref,alt,r2,dosage,result,ledger);
            };
            if (vcf) PlinkDsVcf.scan(genotypes,field,samples,p107,sink,manifest,warnings);
            else PlinkDsBgen.scan(genotypes,sample,field,ids,sink,manifest,warnings);
        }
        manifest.put("autosomal_markers",counts.get(0).total());
        for (var count : counts) count.finish(warnings);
    }

    private static final class Counts {
        final PlinkStrata.Panel panel;
        final Map<String,Object> entry;
        final String prefix;
        long passed, failed, filtered, penalized;

        Counts(PlinkStrata.Panel panel, Map<String,Object> entry, String prefix) {
            this.panel = panel;
            this.entry = entry;
            this.prefix = prefix;
        }

        long total() { return passed + failed + filtered; }

        void test(String model, boolean p107, String chrom, String pos, String id, String ref, String alt,
                  String r2, double[] dosage, BufferedWriter result, BufferedWriter ledger) throws IOException {
            boolean binary = !model.equals("linear");
            int n = 0, cases = 0;
            double sum = 0, caseSum = 0;
            for (var row : panel.complete()) {
                double d = dosage[row.index()];
                if (Double.isNaN(d)) continue;
                n++;
                sum += d;
                if (binary && row.y() == 1) {
                    cases++;
                    caseSum += d;
                }
            }
            int controls = n - cases;
            double controlSum = sum - caseSum;
            double mac = Math.min(sum,2.0*n - sum);
            // Check both alleles in both classes before attempting ordinary logistic regression.
            boolean separated = binary && cases > 0 && controls > 0 && mac > 0
                    && (caseSum == 0 || caseSum == 2.0*cases || controlSum == 0 || controlSum == 2.0*controls);
            String status = "PASS", method = "NA", logP = "NA";
            if (p107 && (Double.parseDouble(r2) < .3 || mac < 1)) {
                status = Double.parseDouble(r2) < .3 ? "R2_LT_0.3" : "MAC_LT_1";
                filtered++;
            } else {
                String values = "NA\tNA\tNA\tNA";
                try {
                    if (n <= panel.terms() + 2) throw new IOException("INSUFFICIENT_OBSERVATIONS");
                    if (binary && (cases == 0 || controls == 0)) throw new IOException("ONE_CLASS");
                    if (mac == 0) throw new IOException("CONST_ALLELE");
                    if (separated && model.equals("logistic")) throw new IOException("SEPARATION");
                    var fit = PlinkStrata.fit(panel,panel.terms(),dosage,n,separated ? "firth" : model);
                    boolean firth = fit.method().startsWith("firth");
                    if (firth) penalized++;
                    method = firth ? "firth" : fit.method();
                    logP = Double.toString(-fit.lp()/Math.log(10));
                    values = fit.beta() + "\t" + fit.se() + "\t" + Math.exp(fit.lp()) + "\t" + (firth ? "Y" : "N");
                    passed++;
                } catch (IOException unavailable) {
                    status = unavailable.getMessage();
                    failed++;
                }
                String freq = n == 0 ? "NA" : Double.toString(sum/(2.0*n));
                result.write(prefix + id + "\t" + ref + "\t" + alt + "\t" + alt + "\t" + freq + "\t"
                        + n + "\t" + values + "\t" + status + "\n");
            }
            String classes = binary ? cases + "\t" + caseSum + "\t" + controls + "\t" + controlSum
                                    : "NA\tNA\tNA\tNA";
            ledger.write(prefix + chrom + "\t" + pos + "\t" + id + "\t" + r2 + "\t" + n + "\t" + sum
                    + "\t" + mac + "\t" + classes + "\t" + (separated ? "Y" : "N") + "\t" + method + "\t" + logP + "\t" + status + "\n");
        }

        void finish(List<String> warnings) throws IOException {
            entry.put("passed",passed);
            entry.put("failed",failed);
            entry.put("firth",penalized);
            entry.put("filtered",filtered);
            if (passed == 0) throw new IOException("No reportable estimates for " + panel.group()
                    + " (" + filtered + " filtered, " + failed + " unavailable). Check coverage, variation, "
                    + "class balance, covariate rank and model choice");
            if (penalized > 0) warnings.add("WARNING. " + panel.group() + " has " + penalized
                    + " Java Firth fits. Convergence can differ from PLINK 2, especially under separation. "
                    + "Review ZERO_CLASS_ALLELE and METHOD in variant-ledger.tsv. Confirm critical fits with "
                    + "--engine plink2 and check ERRCODE before reporting. Exclude UNFINISHED results.");
            if (failed > 0) warnings.add("WARNING. " + panel.group() + " has " + failed
                    + " unavailable estimates. Exclude non-PASS rows. Check variant-ledger.tsv for causes.");
            if (filtered > 0) warnings.add("WARNING. P107 filters excluded " + filtered
                    + " markers. Review R2 and MAC in variant-ledger.tsv.");
        }
    }
}
