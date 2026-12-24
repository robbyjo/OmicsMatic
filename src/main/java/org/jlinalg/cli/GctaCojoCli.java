/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.GctaCojo;
import org.jlinalg.genetics.GctaCojo.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Native external-reference COJO operations. Existing original GCTA requests stay separate. */
final class GctaCojoCli {
    private GctaCojoCli() {}

    static final String HELP = """
        gcta-tools cojo --bfile PREFIX --cojo-file SUMMARY.ma --out NEW
          --mode select [--p 5e-8] | --mode joint | --mode condition --condition IDS
            or --mode reciprocal --pairs PAIRS.tsv [--other-file SECOND.ma] [--p 1.3e-8]
          [--chr 1] [--extract IDS] [--window-kb 10000] [--collinear 0.9] [--diff-freq 0.2]
        Native Java approximate conditional and joint analysis with external LD.
        Use an ancestry-matched autosomal PLINK BED/BIM/FAM reference and an
        eight-column summary headed SNP A1 A2 freq b se p N. Use one ID per line.
        Inspect excluded.tsv, WARNINGS.md and analysis-status.json before use.
        Exit 3 skips unavailable inputs. Exit 2 rejects invalid models or inputs.
        See docs/literature/gcta-cojo.md. Original GCTA workflows use --request.

        """;

    private static final String[] BASE = {"Chr","SNP","bp","refA","freq","b","se","p"};
    private static final Set<String> OPTIONS = Set.of("bfile","cojo-file","mode","out","p",
            "pairs","other-file","chr","condition","extract","window-kb","collinear","diff-freq");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.equals(args,new String[]{"--help"})) {
            out.print(HELP);
            return 0;
        }
        Map<String,String> options;
        try {
            options = FollowupSupport.options(args,OPTIONS);
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See gcta-tools cojo --help.");
            return 2;
        }
        return execute("gcta-tools","cojo",options,out,err,(dir,manifest,warnings) -> {
            if ("reciprocal".equals(options.get("mode"))) {
                reciprocal(options,dir,manifest,warnings);
                return;
            }
            if (options.containsKey("pairs") || options.containsKey("other-file"))
                throw new IOException("Use --pairs and --other-file only in reciprocal mode");
            Mode mode = switch (FollowupSupport.required(options,"mode")) {
                case "select" -> Mode.SELECT;
                case "joint" -> Mode.JOINT;
                case "condition" -> Mode.CONDITION;
                default -> throw new IOException("Use --mode select, joint or condition");
            };
            if (options.containsKey("condition") != (mode == Mode.CONDITION))
                throw new IOException("Use --condition IDS exactly when --mode condition is specified");
            if (options.containsKey("p") && mode != Mode.SELECT)
                throw new IOException("Use --p only in select mode");
            Options cfg = new Options(mode,1000L*FollowupSupport.integer(options,"window-kb",10000,1,100000),
                    FollowupSupport.number(options,"p",5e-8),FollowupSupport.number(options,"collinear",.9));
            var data = GctaCojoInputs.read(options,manifest,warnings);
            var markers = data.markers();
            Result result = GctaCojo.fit(markers,data.variance(),cfg,data.condition());

            manifest.put("engine","native-java-cojo-external-ld");
            manifest.put("mode",options.get("mode"));
            manifest.put("variance",data.variance());
            manifest.put("window_bp",cfg.windowBp());
            manifest.put("collinearity_threshold",cfg.collinear());
            manifest.put("joint_or_given",result.joint().size());
            manifest.put("conditional_rows",result.conditional().size());
            if (mode == Mode.SELECT) {
                manifest.put("p_threshold",cfg.threshold());
                if (cfg.threshold() > 1e-3)
                    warnings.add("P threshold exceeds 0.001. Backward elimination follows forward selection. "
                            + "Conditional rows use the final retained model.");
                try (var steps = output(dir,"selection.tsv","step","action","SNP","p")) {
                    int number = 0;
                    for (Step step : result.trace())
                        steps.printRecord(++number,step.action(),markers.get(step.index()).id(),step.p());
                }
                if (result.joint().isEmpty())
                    warnings.add("No signal selected. The result tables contain headers only. "
                            + "Check summary scale, retained variants and selection threshold.");
            }
            try (var table = output(dir,"excluded.tsv","id","reason")) {
                for (var e : data.excluded()) table.printRecord(e.id(),e.reason());
            }
            if (mode == Mode.CONDITION) {
                try (var table = output(dir,"given.tsv",BASE)) {
                    for (Estimate e : result.joint())
                        table.printRecord(original(markers.get(e.index()),e).toArray());
                }
            } else {
                writeEffects(dir,markers,result.joint(),result.ld());
                writeLd(dir,markers,result);
            }
            if (mode != Mode.JOINT) {
                writeEffects(dir,markers,result.conditional(),null);
                int missing = 0;
                try (var reason = output(dir,"unavailable.tsv","SNP","reason")) {
                    for (Estimate e : result.conditional()) {
                        if (Double.isNaN(e.p())) {
                            missing++;
                            reason.printRecord(markers.get(e.index()).id(),e.status());
                        }
                    }
                }
                if (missing > 0) warnings.add(missing + " conditional results are NA. Check unavailable.tsv "
                        + "for collinearity or variance limits. Review the LD reference and conditioning set.");
            }
            warnings.add("Approximate external-LD results. Confirm ancestry, assembly, alleles and the study's "
                    + "selection rules. Marginal P is recomputed from b/se. Column n is the estimated effective N.");
        });
    }


    private static void reciprocal(Map<String,String> options, Path dir, Map<String,Object> manifest,
                                   List<String> warnings) throws IOException {
        if (options.containsKey("condition"))
            throw new IOException("Use --pairs for reciprocal analysis");
        Options cfg = new Options(Mode.CONDITION,1000L*FollowupSupport.integer(options,"window-kb",10000,1,100000),
                FollowupSupport.number(options,"p",1.3e-8),FollowupSupport.number(options,"collinear",.9));
        var pairs = new ArrayList<Pair>();
        var seen = new HashSet<Pair>();
        var file = AnalysisFileSupport.input(options,"pairs");
        try (var reader = GenomicsemData.reader(file.path())) {
            if (!"first\tsecond".equals(GenomicsemData.line(reader,16384)))
                throw new IOException("Expected first and second as two TSV columns in --pairs");
            for (String line; (line = GenomicsemData.line(reader,16384)) != null;) {
                String[] f = line.split("\t",-1);
                if (f.length != 2 || f[0].equals(f[1]) || f[0].isBlank() || f[1].isBlank()
                        || !seen.add(new Pair(f[0],f[1])))
                    throw new IOException("Check pair row " + (pairs.size()+2) + " for distinct IDs and unique order");
                pairs.add(new Pair(f[0],f[1]));
            }
        }
        if (pairs.isEmpty()) throw new IOException("Supply at least one ordered pair");
        file.check();
        if (!file.sha256().equals(FollowupSupport.hash(file.path())))
            throw new IOException("Pair file changed. Restore original inputs and retry");
        manifest.put("pair_sha256",file.sha256());
        manifest.put("engine","native-java-cojo-reciprocal");
        manifest.put("threshold",cfg.threshold());
        manifest.put("window_bp",cfg.windowBp());
        manifest.put("collinearity_threshold",cfg.collinear());
        var stats1 = new LinkedHashMap<String,Object>();
        var data = GctaCojoInputs.read(options,stats1,warnings);
        manifest.put("first_trait",stats1);
        var first = GctaCojo.conditionalPairs(data.markers(),data.variance(),cfg,pairs);
        var other = data;
        if (options.containsKey("other-file")) {
            var opts = new LinkedHashMap<>(options);
            opts.put("cojo-file",FollowupSupport.required(options,"other-file"));
            var stats2 = new LinkedHashMap<String,Object>();
            other = GctaCojoInputs.read(opts,stats2,warnings);
            manifest.put("second_trait",stats2);
            if (!(stats1.get("input_sha256") instanceof Map<?,?> a)
                    || !(stats2.get("input_sha256") instanceof Map<?,?> b))
                throw new IOException("Missing reference identities");
            for (String name : List.of("bed","bim","fam","extract"))
                if (!Objects.equals(a.get(name),b.get(name)))
                    throw new IOException("Reference changed between traits. Restore the panel and retry");
        }
        var reversed = pairs.stream().map(p -> new Pair(p.given(),p.target())).toList();
        var second = GctaCojo.conditionalPairs(other.markers(),other.variance(),cfg,reversed);
        int unknown = 0;
        try (var t = output(dir,"reciprocal.tsv","first","second","first_A1","second_A1",
                "first_bC","first_se","first_pC","second_bC","second_se","second_pC","either_passes")) {
            for (int i = 0; i < pairs.size(); i++) {
                Pair pair = pairs.get(i);
                Estimate a = first.get(i), b = second.get(i);
                boolean incomplete = Double.isNaN(a.p()) || Double.isNaN(b.p());
                if (incomplete) unknown++;
                String pass = a.p() <= cfg.threshold() || b.p() <= cfg.threshold() ? "YES" : incomplete ? "NA" : "NO";
                t.printRecord(pair.target(),pair.given(),data.markers().get(a.index()).a1(),
                        other.markers().get(b.index()).a1(),show(a.beta()),show(a.se()),show(a.p()),
                        show(b.beta()),show(b.se()),show(b.p()),pass);
            }
        }
        try (var t = output(dir,"excluded.tsv","trait","id","reason")) {
            for (var e : data.excluded()) t.printRecord("first",e.id(),e.reason());
            if (other != data)
                for (var e : other.excluded()) t.printRecord("second",e.id(),e.reason());
        }
        if (unknown > 0) warnings.add(unknown + " pairs have unavailable conditional statistics. "
                + "Check LD collinearity and variance limits before interpreting these pairs.");
        warnings.add("Check pair eligibility and ancestry separately. The either-direction threshold is a screening "
                + "rule. Use the intended trait order and check whether both traits use the same LD reference.");
    }

    private static Object show(double x) { return Double.isNaN(x) ? "NA" : x; }

    private static ArrayList<Object> original(Marker v, Estimate e) {
        return new ArrayList<>(List.of(v.chromosome(),v.id(),v.position(),v.a1(),v.freq(),v.beta(),v.se(),e.marginalP()));
    }

    private static void writeEffects(Path dir, List<Marker> markers, List<Estimate> rows, double[][] ld)
            throws IOException {
        boolean joint = ld != null;
        var header = new ArrayList<>(List.of(BASE));
        header.addAll(List.of("n","freq_geno"));
        header.addAll(joint ? List.of("bJ","bJ_se","pJ","LD_r") : List.of("bC","bC_se","pC"));
        try (var table = output(dir,joint ? "joint.tsv" : "conditional.tsv",header.toArray(String[]::new))) {
            for (int i = 0; i < rows.size(); i++) {
                Estimate e = rows.get(i);
                Marker v = markers.get(e.index());
                var row = original(v,e);
                row.add(e.effectiveN());
                row.add(v.refFreq());
                if (Double.isNaN(e.p())) Collections.addAll(row,"NA","NA","NA");
                else Collections.addAll(row,e.beta(),e.se(),e.p());
                if (joint) row.add(i+1 < rows.size() ? ld[i][i+1] : 0.0);
                table.printRecord(row.toArray());
            }
        }
    }

    private static void writeLd(Path dir, List<Marker> markers, Result result) throws IOException {
        String[] labels = new String[result.joint().size()+1];
        labels[0] = "SNP";
        for (int i = 1; i < labels.length; i++) labels[i] = markers.get(result.joint().get(i-1).index()).id();
        try (var table = output(dir,"ld.tsv",labels)) {
            Object[] row = new Object[labels.length];
            for (int i = 1; i < labels.length; i++) {
                row[0] = labels[i];
                for (int j = 1; j < labels.length; j++) row[j] = result.ld()[i-1][j-1];
                table.printRecord(row);
            }
        }
    }
}
