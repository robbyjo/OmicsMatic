/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.WilcoxLikelihood.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Reintegrate the carrier likelihood and refine the Java solution with base R optim. */
final class WilcoxOptim {
    private WilcoxOptim() {}
    static void run(Pin runtime, Map<String,Map<String,Pair>> counts, String mode,
                    Path dir, Map<String,Object> meta, int seconds) throws Exception {
        Path script=dir.resolve("wilcox-optim.R"), data=dir.resolve("counts.tsv"), log=dir.resolve("optim.log");
        try (var r=BurdenTableCli.class.getResourceAsStream("/org/jlinalg/cli/wilcox-optim.R")) {
            if (r==null) throw new VariantScoreAnalysis.Unavailable("Rebuild the CLI with the wilcox-optim.R resource");
            Files.copy(r,script);
        }
        try (var writer=VariantScoreAnalysis.output(dir,"counts.tsv",WilcoxCli.HEADER)) {
            var first=counts.values().iterator().next().keySet();
            for (var entry:counts.entrySet()) {
                for (String gene:mode.equals("single") ? entry.getValue().keySet() : first) {
                    var pair=entry.getValue().get(gene);
                    for (String sex:List.of("F","M")) {
                        var c=sex.equals("F") ? pair.female() : pair.male();
                        if (c!=null) writer.printRecord(entry.getKey(),gene,sex,c.n0(),c.n1(),c.n2(),c.n3(),
                                c.c0(),c.c1(),c.c2(),c.c3());
                    }
                }
            }
        }
        meta.put("rscript_sha256",runtime.sha256());
        meta.put("adapter_sha256",FollowupSupport.hash(script));
        int code=process(List.of(runtime.path().toString(),"--vanilla","wilcox-optim.R","counts.tsv",mode),log,dir,seconds);
        runtime.check();
        if (code==3) throw new VariantScoreAnalysis.Unavailable("Check the R installation. "+diagnostic(log));
        if (code!=0) throw new IOException("R optimization failed. Inspect counts and R setup. "+diagnostic(log));
        Map<String,Double> expected=new LinkedHashMap<>();
        try (var table=open(dir.resolve("single.tsv"),"logLik")) {
            for (var row:table) expected.put("single"+(expected.size()+1),number(field(row,"logLik"),"logLik"));
        }
        if (!mode.equals("single")) try (var table=open(dir.resolve("joint.tsv"),"logLik")) {
            for (var row:table) expected.put("joint",number(field(row,"logLik"),"logLik"));
        }
        if (!Files.isRegularFile(dir.resolve("optim.tsv")))
            throw new IOException("Missing optim.tsv. Check the --rscript executable");
        try (var table=open(dir.resolve("optim.tsv"),"target","logLik","difference","convergence")) {
            for (var row:table) {
                String target=field(row,"target");
                Double ll=expected.remove(target);
                double actual=number(field(row,"logLik"),"logLik");
                double diff=number(field(row,"difference"),"difference");
                if (ll==null || !"0".equals(field(row,"convergence")) || Math.abs(actual-ll)>1e-6
                        || Math.abs(diff)>1e-6 || Math.abs((actual-ll)-diff)>1e-8)
                    throw new IOException("Unconfirmed R fit for "+target+". Check convergence and parameter bounds. "+diagnostic(log));
            }
        }
        if (!expected.isEmpty()) throw new IOException("Missing R checks for "+expected.keySet());
        Files.delete(data);
        Files.delete(script);
        meta.put("r_optim_check","matched");
    }
}
