/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import static org.jlinalg.cli.FollowupSupport.required;

/** Stream one panel, counting copies of the signed posterior's A1 on a single autosome. */
final class PlinkNativeScore {
    static final String ENGINE = "java-dosage-v1";
    private PlinkNativeScore() {}

    static void run(Map<String,String> o, Path source, Path panel, Path sample, Path dir,
                    Map<String,Object> manifest, List<String> warnings) throws IOException {
        var spec = PlinkScoreParts.Spec.parse(o);
        boolean vcf = o.containsKey("vcf"), mean = spec.missing().equals("mean");
        String field = required(o, vcf ? "dosage" : "ref-mode");
        var samples = vcf ? PlinkDsVcf.samples(panel,field) : List.<String>of();
        var ids = vcf ? samples.stream().map(s -> new PlinkGlmInputs.Id("0",s)).toList()
                      : PlinkDsBgen.samples(panel,sample,field);
        if (mean) {
            if (ids.size() < 50)
                throw new IOException("Mean imputation requires at least 50 samples. Supply a larger panel or choose --missing omit");
            if (sample != null) checkFounders(sample);
            warnings.add("WARNING. Mean imputation treats all participants as founders. Verify ancestry and relatedness "
                    + "before interpreting scores. Use PLINK 2 for pedigrees or choose --missing omit.");
        }

        manifest.put("engine","java");
        manifest.put("score_engine",ENGINE);
        manifest.put("score_model_id",spec.model());
        manifest.put("score_chromosome",spec.chr());
        manifest.put("effect_allele","A1");
        manifest.put("genotypes",(vcf ? "VCF " : "BGEN ") + field);
        var weights = PlinkScoreWeights.read(source,spec.chr());
        Map<String,PlinkDosageReports.Marker> matched = new HashMap<>();
        var scores = new Scores(ids.size(),mean);
        try (var variants = Files.newBufferedWriter(dir.resolve("result.sscore.vars"));
             var ledger = Files.newBufferedWriter(dir.resolve("score-dosages.tsv"))) {
            ledger.write("ID\tA1\tOBS_CT\tMISSING_CT\tOBSERVED_A1_SUM\tIMPUTED_A1_PER_MISSING\n");
            PlinkDsVcf.Sink sink = (chr,pos,id,ref,alt,r2,dosage) -> {
                scores.panelSize++;
                var w = weights.get(id);
                if (w == null) return;
                var marker = new PlinkDosageReports.Marker(chr,Integer.toString(Integer.parseInt(pos)),ref,alt);
                if (matched.putIfAbsent(id,marker) != null) throw new IOException("Duplicate panel marker " + id);
                boolean reverse = w.countsRef(Integer.toString(spec.chr()),marker);
                if (w.exclusion(spec) != null) return;
                scores.add(w,reverse,dosage,ledger);
                variants.write(id + "\n");
            };
            if (vcf) PlinkDsVcf.scan(panel,field,samples,false,sink,manifest,warnings);
            else PlinkDsBgen.scan(panel,sample,field,ids,sink,manifest,warnings);
        }
        int count = PlinkScoreWeights.prepare(weights,spec.chr(),matched,spec.absent().equals("skip"),dir,warnings,spec);
        manifest.put("autosomal_markers",scores.panelSize);
        manifest.put("score_unobserved_markers",scores.empty);
        if (scores.empty > 0)
            warnings.add("WARNING. " + scores.empty + " scored markers have no observed dosages. "
                    + (mean ? "Imputed one A1 copy for each sample." : "Omitted these calls from every denominator.")
                    + " Check score-dosages.tsv before interpreting scores.");
        Path psam = dir.resolve("samples.psam");
        scores.write(ids,psam,dir.resolve("result.sscore"),count);
        PlinkScoreParts.finish(spec,count,psam,dir,manifest,warnings);
    }

    private static void checkFounders(Path sample) throws IOException {
        try (var in = Files.newBufferedReader(sample)) {
            String[] fields = in.readLine().strip().split("\\s+");
            for (String name : fields)
                if (name.matches("(?i)father|mother|pat|mat|paternal_id|maternal_id"))
                    throw new IOException("Native mean imputation requires a founder-only panel without pedigree "
                            + "columns. Use --engine plink2 to account for parents or select --missing omit");
        }
    }

    private static final class Scores {
        final boolean mean;
        final long[] called;
        final double[] named;
        final PlinkScoreTotals.Sum[] sums;
        long panelSize;
        int empty;

        Scores(int n, boolean mean) {
            this.mean = mean;
            called = new long[n];
            named = new double[n];
            sums = new PlinkScoreTotals.Sum[n];
            for (int i = 0; i < n; i++) sums[i] = new PlinkScoreTotals.Sum();
        }

        void add(PlinkScoreWeights.Weight w, boolean reverse, double[] dosage, java.io.Writer ledger)
                throws IOException {
            if (dosage.length != called.length) throw new IOException("Sample count changed at " + w.id());
            double beta = Double.parseDouble(w.beta()), observed = 0;
            int n = 0;
            for (int i = 0; i < dosage.length; i++) {
                double d = dosage[i];
                if (Double.isNaN(d)) continue;
                double copies = reverse ? 2 - d : d;
                observed += copies;
                named[i] += copies;
                called[i] += 2;
                n++;
                add(i,beta * copies,w.id());
            }
            // Only the effect sum and denominator include imputed calls. A fully missing
            // biallelic marker has frequency 1/2 in the reference scoring operation.
            if (n == 0) empty++;
            double fill = n == 0 ? 1 : observed / n;
            if (mean && n < dosage.length)
                for (int i = 0; i < dosage.length; i++)
                    if (Double.isNaN(dosage[i])) add(i,beta * fill,w.id());
            ledger.write(w.id()+"\t"+w.a1()+"\t"+n+"\t"+(dosage.length-n)+"\t"+observed+"\t"
                    +(mean && n < dosage.length ? Double.toString(fill) : "NA")+"\n");
        }

        private void add(int i, double value, String id) throws IOException {
            sums[i].add(value);
            if (!Double.isFinite(sums[i].value())) throw new IOException("Score overflow at " + id + ". Check BETA scale");
        }

        void write(List<PlinkGlmInputs.Id> ids, Path psam, Path report, int count) throws IOException {
            try (var samples = Files.newBufferedWriter(psam); var out = Files.newBufferedWriter(report)) {
                samples.write("#FID\tIID\n");
                out.write(PlinkScoreTotals.HEADER + "\n");
                for (int i = 0; i < ids.size(); i++) {
                    String key = ids.get(i).fid() + "\t" + ids.get(i).iid();
                    samples.write(key + "\n");
                    long denom = mean ? 2L * count : called[i];
                    double sum = sums[i].value();
                    String avg = denom == 0 ? "NA" : Double.toString(sum / denom);
                    out.write(key+"\t"+called[i]+"\t"+denom+"\t"+named[i]+"\t"+avg+"\t"+sum+"\n");
                }
            }
        }
    }
}
