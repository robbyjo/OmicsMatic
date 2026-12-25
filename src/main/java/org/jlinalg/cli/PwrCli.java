/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Batch interface to the scalar calculations in CRAN pwr 1.3-0. */
final class PwrCli {
    private PwrCli() {}

    private static final String HELP = """
            pwr --input designs.tsv[.gz] --out NEW
              Native statistical power and effect sizes. Each row requires unique id and test.
              Supply the listed fields plus power and sig.level (default 0.05). Leave one
              numeric parameter missing to calculate it. Use literal NA to solve sig.level.
              p / 2p: h,n     2p2n: h,n1,n2      norm / t: d,n      t2n: d,n1,n2
              r: r,n          anova: k,n,f        f2: u,v,f2        chisq: w,N,df (df fixed)
              Optional alternative two.sided|less|greater for p,2p,2p2n,norm,t,t2n,r.
              For t only, type two.sample|one.sample|paired. n counts pairs for paired t.
              Effect rows need only ES.h (p1,p2), ES.w1 (P0,P1), ES.w2 (P) or cohen.ES
              (test.family p|t|r|anov|chisq|f2 and size small|medium|large).
              Use comma-separated probabilities and separate matrix rows with semicolons.
              Check power.tsv for unrounded solutions and power at the ceiling of solved
              counts. Review WARNINGS.md. Exit 3 requires restoring the input. For exit 2,
              correct the specified row or options, then retry with a new output directory.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input", "out"));
            return VariantScoreAnalysis.execute("pwr", "calculate", opts, out, err,
                    (dir, manifest, warnings) -> calculate(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See pwr --help.");
            return 2;
        }
    }

    private static void calculate(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                  List<String> warnings) throws IOException {
        var pin = input(opts, "input");
        var ids = new HashSet<String>();
        var counts = new TreeMap<String,Integer>();
        var names = new ArrayList<>(List.of("id","test","solved","value","power","recomputed_power",
                "ceiling","ceiling_power","alternative","type"));
        names.addAll(PwrAnalysis.NUMERIC);
        try (var in = open(pin.path(), "id", "test");
             var out = VariantScoreAnalysis.output(dir,"power.tsv",names.toArray(String[]::new))) {
            for (String key : in.getHeaderNames())
                if (!PwrAnalysis.FIELDS.contains(key)) throw new IOException("Unknown input column " + key);
            for (var row : in) {
                String id = field(row,"id"), test = field(row,"test");
                if (!ids.add(id)) throw new IOException("Duplicate id " + id);
                var args = new LinkedHashMap<String,String>();
                for (String key : in.getHeaderNames()) {
                    if (!key.equals("id") && !key.equals("test") && !row.get(key).isBlank())
                        args.put(key,row.get(key).strip());
                }
                try {
                    var result = PwrAnalysis.calculate(test, args);
                    var record = new Object[names.size()];
                    record[0] = id;
                    record[1] = test;
                    for (int i = 2; i < record.length; i++) record[i] = result.getOrDefault(names.get(i),"NA");
                    out.printRecord(record);
                    counts.merge(test,1,Integer::sum);
                    if (result.get("ceiling_power") instanceof Double cp && cp < (double) result.get("power"))
                        warnings.add(id + " falls below target at the rounded count. Review the target and direction before use.");
                    if (result.get("recomputed_power") instanceof Double rp
                            && Math.abs(rp - (double) result.get("power")) > 1e-4)
                        warnings.add(id + " has a power residual above 0.0001. Review the unrounded solution and recomputed_power.");
                } catch (IllegalArgumentException | ArithmeticException | IOException ex) {
                    throw new IOException("Row " + row.getRecordNumber() + " (" + id + ", " + test + "). " + ex.getMessage(),ex);
                }
            }
        }
        if (ids.isEmpty()) throw new IOException("Supply at least one design row");
        pin.check();
        manifest.put("reference","CRAN pwr 1.3-0");
        manifest.put("input",pin.path().toString());
        manifest.put("input_sha256",pin.sha256());
        manifest.put("designs",counts);
        manifest.put("root_tolerance",PwrAnalysis.TOL);
    }
}
