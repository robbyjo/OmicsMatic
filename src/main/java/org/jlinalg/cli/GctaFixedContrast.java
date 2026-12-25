/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.*;
import org.jlinalg.inference.LinearHypothesis;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Explicit model sources, shared fixed-effect inference and R023 marginal prediction. */
final class GctaFixedContrast {
    private GctaFixedContrast() {}

    static final String HELP = """
        gcta-tools fixed-contrast --format FORMAT --input FILE --out NEW
          family   Direct paired effects, SEs, covariance, mean_size and lambda.
          points   Paired coefficients without inference when covariance is unavailable.
          log      Completed GCTA log with --hsq FILE and --terms MAP.tsv.
          reml     Prepared phenotype with --gcta EXE --mgrm LIST --qcovar FILE --covar FILE
                   --terms MAP.tsv [--timeout SECONDS]. Tested Windows GCTA 1.95.1 only.
          gls      Numeric design headed id y TERM... with --covariance V.tsv.
          effects  Coefficients headed term beta se with --covariance S.tsv.
          For model inputs add --contrasts WEIGHTS.tsv or --predictions PAIRS.tsv.
          Optional --families ANC.tsv estimates the prediction profile by Gaussian REML.
          Read WARNINGS.md. Exit 3 skips unavailable inputs, exit 2 rejects invalid data.
          See docs/literature/gcta-fixed-contrast.md.

        """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var o=FollowupSupport.options(args,Set.of("format","input","out","terms","hsq",
                    "covariance","contrasts","predictions","families","gcta","mgrm","qcovar","covar","timeout"));
            return VariantScoreAnalysis.execute("gcta-tools","fixed-contrast",o,out,err,
                    (dir,m,w)->new Inputs(o,m).analyze(dir,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See gcta-tools fixed-contrast --help."); return 2;
        }
    }

    static String label(CSVRecord row,String key) throws IOException {
        String v=field(row,key);
        if (!v.equals(v.strip()) || v.chars().anyMatch(Character::isISOControl))
            throw new IOException("Invalid whitespace in "+key+" on row "+row.getRecordNumber());
        return v;
    }

    static double value(CSVRecord row,String name) throws IOException {
        return number(field(row,name),name);
    }

    static void requireColumns(CSVParser input,Set<String> expected) throws IOException {
        if (!expected.equals(new HashSet<>(input.getHeaderNames())))
            throw new IOException("Expected only the columns "+expected);
    }

    static final class Inputs {
        final Map<String,String> options;
        final Map<String,Object> meta;
        private final List<Pin> pins=new ArrayList<>();
        private final Map<String,String> hashes=new TreeMap<>();
        Inputs(Map<String,String> options, Map<String,Object> meta) {
            this.options=options; this.meta=meta;
        }

        Path use(String key) throws IOException { return remember(key,input(options,key)); }
        Path remember(String key,Pin pin) {
            pins.add(pin);
            hashes.put(key,pin.sha256());
            return pin.path();
        }

        void analyze(Path dir,List<String> warnings) throws Exception {
            String format=FollowupSupport.required(options,"format");
            boolean direct=format.equals("family") || format.equals("points"), predict=direct || options.containsKey("predictions");
            var allowed=new HashSet<>(Set.of("input","format","out"));
            switch (format) {
                case "family","points" -> { }
                case "log" -> allowed.addAll(Set.of("terms","hsq"));
                case "reml" -> allowed.addAll(Set.of("terms","gcta","mgrm","qcovar","covar","timeout"));
                case "gls","effects" -> allowed.add("covariance");
                default -> throw new IOException("Unknown fixed-contrast format "+format);
            }
            if (!direct) allowed.add(predict ? "predictions" : "contrasts");
            if (predict) allowed.add("families");
            for (String k:options.keySet()) if (!allowed.contains(k)) throw new IOException("Incompatible option --"+k);
            Path source=use("input");
            meta.put("pinned_inputs",hashes);
            meta.put("format",format);
            Path plan=direct ? source : use(predict ? "predictions" : "contrasts");
            FamilyPrediction.Profile profile=options.containsKey("families") ?
                    FamilyPrediction.fit(use("families"),meta,warnings) : null;
            GctaFixedModel model=switch (format) {
                case "family","points" -> null;
                case "log" -> GctaFixedRuntime.read(source,use("hsq"),use("terms"),meta,warnings);
                case "reml" -> GctaFixedRuntime.fit(this,source,dir,warnings);
                case "gls" -> GctaFixedModel.gls(source,use("covariance"),warnings);
                case "effects" -> GctaFixedModel.effects(source,use("covariance"));
                default -> throw new AssertionError();
            };
            if (model!=null) model.write(dir);
            if (format.equals("points")) FamilyPrediction.points(plan,profile,dir,warnings);
            else if (predict) FamilyPrediction.run(plan,model,profile,dir,warnings);
            else contrasts(plan,model,dir,warnings);
            for (Pin pin:pins) pin.check();
        }
    }

    private static void contrasts(Path file,GctaFixedModel model,Path dir,List<String> warnings) throws IOException {
        int n=model.beta().length;
        var weights=new LinkedHashMap<String,double[]>();
        var seen=new HashSet<List<String>>();
        try (var input=open(file,"id","term","weight")) {
            requireColumns(input,Set.of("id","term","weight"));
            for (CSVRecord row:input) {
                String id=label(row,"id"),term=label(row,"term");
                if (!seen.add(List.of(id,term))) throw new IOException("Duplicate contrast term "+term+" for "+id);
                weights.computeIfAbsent(id,k->new double[n])[model.index(term)]=value(row,"weight");
            }
        }
        if (weights.isEmpty()) throw new IOException("No contrast weights supplied");
        warnings.add("Single-row two-sided Wald tests use the supplied fixed covariance and unadjusted probabilities. "
                + "Confirm coefficient order and units. Unlisted terms have zero weight.");
        double[] covariance=Arrays.stream(model.covariance()).flatMapToDouble(Arrays::stream).toArray();
        try (var w=output(dir,"results.tsv","id","estimate","se","variance","z","p","lower","upper")) {
            for (var e:weights.entrySet()) {
                var result=LinearHypothesis.chiSquareTest(model.beta(),covariance,new double[][]{e.getValue()});
                double estimate=result.estimates()[0],variance=result.covariance()[0],se=Math.sqrt(variance);
                double z=estimate/se,delta=1.959963984540054*se;
                if (!(se>0) || !Double.isFinite(z) || !Double.isFinite(variance) || !Double.isFinite(result.pValue())
                        || !Double.isFinite(estimate-delta) || !Double.isFinite(estimate+delta))
                    throw new IOException("Invalid variance or non-finite contrast "+e.getKey());
                w.printRecord(e.getKey(),estimate,se,variance,z,result.pValue(),estimate-delta,estimate+delta);
            }
        }
    }
}
