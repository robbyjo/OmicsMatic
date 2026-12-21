/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

final class SmtFit {
    private SmtFit() {}

    static void run(String op,List<Path> files,List<String> names,Map<String,String> opts,
                    Path dir,Map<String,Object> meta,List<String> warnings) throws IOException {
        boolean blup=switch (opts.getOrDefault("mode","ols")) {
            case "ols" -> false;
            case "blup" -> true;
            default -> throw new IOException("Select --mode ols or blup");
        };
        if (!blup && opts.containsKey("meff")) throw new IOException("--meff requires --mode blup");
        double meff=number(opts.getOrDefault("meff","90000"),"meff");
        int count=names.size();
        int targets=FollowupSupport.bool(opts,"all-traits",false)?count:1;
        double[] n,h2,rg;
        if (opts.containsKey("params")) {
            if (List.of("n","h2","rg").stream().anyMatch(opts::containsKey))
                throw new IOException("Choose --params or all three vectors --n --h2 --rg");
            Path params=Path.of(opts.get("params")).toAbsolutePath().normalize();
            n=parameters(params,"ldsc_ns.txt",names,false,meta,warnings);
            h2=parameters(params,"ldsc_h2s.txt",names,false,meta,warnings);
            rg=parameters(params,"ldsc_rgs.txt",names,true,meta,warnings);
            if (Files.exists(params.resolve("SIMULATION_ONLY.txt"))) {
                String caution="SIMULATION ONLY. The correlation was supplied as a scenario parameter. "
                        +"Do not use this result for empirical prediction or claim it as an LDSC estimate.";
                warnings.add(caution);
                Files.writeString(dir.resolve("SIMULATION_ONLY.txt"),caution+"\n");
                meta.put("simulation_only",true);
            }
        } else {
            n=SmtCli.vector(opts,"n",count);
            h2=SmtCli.vector(opts,"h2",count);
            rg=SmtCli.vector(opts,"rg",count*(count-1)/2);
        }
        if (Arrays.stream(h2).anyMatch(x->x>1 || x<=0) || Arrays.stream(rg).anyMatch(x->Math.abs(x)>1))
            warnings.add("Review nonpositive or out-of-range h2 or rG before interpretation. Values are not clipped.");
        meta.put("n",n);
        meta.put("h2",h2);
        meta.put("rg_upper_triangle",rg);
        meta.put("mode",blup?"blup":"ols");
        meta.put(blup?"meff":"mtot",blup?meff:1_000_000);
        meta.put("targets",names.subList(0,targets));
        var fit=SmtModel.fit(n,h2,rg,blup,meff);
        try (var a=Files.newBufferedWriter(dir.resolve("multi_trait.variances"));
             var b=Files.newBufferedWriter(dir.resolve("multi_trait.weights"))) {
            b.write("\t"+String.join("\t",names)+"\n");
            for (int i=0;i<count;i++) {
                a.write(names.get(i)+"\t"+fit.variances()[i]+"\n");
                if (i<targets) {
                    b.write(names.get(i));
                    for (double w:fit.weights()[i]) b.write("\t"+w);
                    b.write("\n");
                }
            }
        }
        if (op.equals("weights")) return;
        boolean scores=op.equals("scores");
        var aligned=SmtInputs.read(files,scores,warnings);
        double[][] result=fit.apply(aligned.values());
        meta.put("aligned_rows",aligned.ids().size());
        try (var writer=Files.newBufferedWriter(dir.resolve(scores?"multi_trait.score":"multi_trait.beta"))) {
            writer.write((scores?"FID\tIID\t":"snpid\tA1\t")+String.join("\t",names.subList(0,targets))+"\n");
            for (int k=0;k<aligned.ids().size();k++) {
                writer.write(aligned.ids().get(k));
                for (int j=0;j<targets;j++) writer.write("\t"+result[j][k]);
                writer.write("\n");
            }
        }
    }

    /** Named headerless files, sorted independently of analysis order. The source fills sparse pairs with zero. */
    private static double[] parameters(Path dir,String file,List<String> names,boolean pairs,
                                       Map<String,Object> meta,List<String> warnings) throws IOException {
        var pin=Pin.read(dir.resolve(file));
        meta.put(file+"_sha256",pin.sha256());
        var seen=new HashSet<String>();
        var values=new HashMap<Set<String>,Double>();
        try (var r=FollowupSupport.textReader(pin.path())) {
            for (String line;(line=r.readLine())!=null;) {
                if (line.isBlank()) continue;
                String[] a=line.strip().split("\\s+");
                int col=pairs?2:1;
                if (a.length<=col || (pairs && a[0].equals(a[1])))
                    throw new IOException("Invalid parameter row in "+file);
                Set<String> key=pairs?Set.of(a[0],a[1]):Set.of(a[0]);
                seen.addAll(key);
                if (values.put(key,number(a[col],file))!=null)
                    throw new IOException("Duplicate entry for "+key+" in "+file);
            }
        }
        pin.check();
        if (!seen.equals(new HashSet<>(names))) throw new IOException("Check trait names and missing estimates in "+file);
        int n=names.size();
        double[] v=new double[pairs?n*(n-1)/2:n];
        int k=0;
        for (int i=0;i<n;i++) {
            if (!pairs) v[k++]=values.get(Set.of(names.get(i)));
            else for (int j=i+1;j<n;j++) {
                var pair=Set.of(names.get(i),names.get(j));
                if (!values.containsKey(pair))
                    warnings.add("Missing rG for "+pair+". SMTpred uses zero here. Verify independence or supply the estimate.");
                v[k++]=values.getOrDefault(pair,0.0);
            }
        }
        return v;
    }
}
