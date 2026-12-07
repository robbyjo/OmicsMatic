/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.finemap.CaviarFineMapping;
import static org.jlinalg.cli.FollowupSupport.*;

final class CaviarNative {
    private CaviarNative() {}
    static final String HELP="""
            caviar finemap --z ZSCORES --ld SIGNED_LD --out NEW [--ld-variants AXIS]
                [--alignment alleles|ids|raw] [--profile standard|p104] [--model-version 2.0|2.2]
                [--max-causal N] [--rho 0.95] [--gamma 0.01] [--configurations true|false]
                [--max-configurations N] Exact enumeration. Set membership uses normalized inclusion mass.
                The p104 profile uses one causal variant, nonzero Z, a pair of variants and max |Z| >= 2.
            """;
    private static final Set<String> OPTIONS=Set.of("z","ld","ld-variants","alignment","out","profile",
        "model-version","max-causal","rho","gamma","configurations","max-configurations");
    static int run(String[] args,PrintStream out,PrintStream err) {
        try {
            var o=options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            int[] code={0};List<String> warnings=new ArrayList<>();
            externalTransaction(o,"caviar finemap",(dir,manifest)->{
                Path work=Files.createDirectory(dir.resolve("work"));
                Path products=Files.createDirectory(dir.resolve("products"));
                try {
                    Map<String,String> hashes=new TreeMap<>();
                    for (String key:List.of("z","ld","ld-variants"))
                        if (o.containsKey(key)) hashes.put(key,hash(CaviarInputs.requireFile(o,key)));
                    manifest.put("input_sha256",hashes);
                    var locus=CaviarInputs.read(o,work,warnings);
                    double[][] ld=readLd(locus);double[] z=readZ(locus);
                    boolean study=o.getOrDefault("profile","standard").equals("p104");
                    String v=o.getOrDefault("model-version",study?"2.0":"2.2");
                    var version=switch(v) {
                        case "2.0" -> CaviarFineMapping.Version.V2_0;
                        case "2.2" -> CaviarFineMapping.Version.V2_2;
                        default -> throw new IllegalArgumentException("Use --model-version 2.0 or 2.2");
                    };
                    int max=integer(o,"max-causal",study?1:Math.min(2,z.length),1,z.length);
                    double rho=finite(o.getOrDefault("rho","0.95"),"rho"), gamma=finite(o.getOrDefault("gamma","0.01"),"gamma");
                    if (study && (max!=1 || !v.equals("2.0") || rho!=.95 || gamma!=.01))
                        warnings.add("P104 reported CAVIAR 2.0, one allowed causal variant and the default rho and gamma. The requested settings describe a sensitivity analysis.");
                    long budget=Long.parseLong(o.getOrDefault("max-configurations","0"));
                    boolean save=bool(o,"configurations",false);
                    try (BufferedWriter writer=save?Files.newBufferedWriter(products.resolve("configurations.tsv")):null) {
                        if (writer!=null) writer.write("input_indices\tcausal_count\tlog_bayes_factor\tposterior\n");
                        var result=CaviarFineMapping.fit(z,ld,max,gamma,rho,version,budget,writer==null?null:(ix,bf,prob)->{
                            var list=new StringJoiner(",");
                            for(int index:ix) list.add(Integer.toString(index+1));
                            writer.write(list+"\t"+ix.length+"\t"+bf+"\t"+prob+"\n");
                        });
                        reports(locus,products,result,max,rho,gamma);
                        if (result.addedToDiagonal()>0) warnings.add("The original determinant rule added "+result.addedToDiagonal()+
                                " to every LD diagonal. Inspect the panel's sample size, duplicate variants and LD rank.");
                        if (!result.positiveDefiniteLd()) warnings.add("The full signed LD matrix passed the original determinant rule but is not positive definite. Check LD rank and panel consistency before interpreting this locus.");
                        if (result.nearSingularConfigurations()>0) warnings.add(result.nearSingularConfigurations()+" enumerated LD submatrices are singular or nearly singular. Native log Bayes factors use the finite low-rank formula. Original releases can fail or produce invalid probabilities for these configurations.");
                        if (result.tiedBoundary()) warnings.add("Variants tie at the credible-set boundary within numerical precision. The native ranking uses input order for exactly equal scores. An upstream build may choose another tied variant.");
                        if (result.linearScaleRangeExceeded()) warnings.add("The native log-space fit exceeds the linear range of an original likelihood or prior calculation. Use the log evidence and inspect the original executable before comparing extreme outputs.");
                        if (rho==1) warnings.add("At rho=1 the native set includes every retained variant. Upstream accumulation can reach one earlier through rounding.");
                    }
                    manifest.put("effect_variance",version.variance());manifest.put("model_version",v);
                    manifest.put("source_commit",studyVersion(v));
                } catch(NoSuchFileException e) {
                    code[0]=3;
                    String reason=e.getMessage();
                    warnings.add(reason.startsWith("P104 locus is ineligible")?"SKIP3. "+reason+" Verify this locus or supply an eligible gene."
                            :"SKIP3. "+reason+". Restore the named input and rerun with a new --out.");
                } catch(IllegalArgumentException | ArithmeticException | IOException e) {
                    code[0]=2;warnings.add("FAIL2. "+e.getMessage()+". Correct the named inputs or settings, check signed LD and Z alignment, and rerun with a new --out.");
                }
                if (code[0]==0) try(var files=Files.list(products)) {
                    for(Path file:files.toList()) Files.move(file,dir.resolve(file.getFileName()));
                }
                removeTree(products);removeTree(work);
                String state=code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",state);manifest.put("warnings",warnings);
                Files.writeString(dir.resolve("analysis-status.json"),"{\"status\":\""+state+"\",\"exit_code\":"+code[0]+"}\n");
                if(!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),"# CAVIAR "+state+"\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            if(code[0]==0) out.println("Wrote native CAVIAR results to "+o.get("out"));
            return code[0];
        } catch(Exception failure) {err.println("FAIL2. "+failure.getMessage()+". See caviar --help.");return 2;}
    }
    private static String studyVersion(String v) {
        return v.equals("2.0")?"3c97144cca75291557b9baa41639a8204dbd79f9":"135b58baffac92b5e9b45f8db78315a9b4d713bc";
    }
    private static double[] readZ(CaviarInputs.Locus locus) throws IOException {
        double[] z=new double[locus.axis().size()];
        try(var in=Files.newBufferedReader(locus.z())) {
            for(int i=0;i<z.length;i++) {
                String[] f=FinemapTables.fields(in.readLine());
                if(f.length!=2 || !f[0].equals(locus.axis().get(i).rsid())) throw new IOException("Prepared Z axis mismatch");
                z[i]=Double.parseDouble(f[1]);
            }
        }
        return z;
    }
    private static double[][] readLd(CaviarInputs.Locus locus) throws IOException {
        int n=locus.axis().size();double[][] ld=new double[n][n];
        try(var in=Files.newBufferedReader(locus.ld())) {
            for(double[] row:ld) {
                String[] f=FinemapTables.fields(in.readLine());
                for(int j=0;j<n;j++) row[j]=Double.parseDouble(f[j]);
            }
        }
        return ld;
    }
    private static void reports(CaviarInputs.Locus locus,Path out,CaviarFineMapping.Result r,int max,double rho,double gamma) throws IOException {
        int size=0;
        try(var post=Files.newBufferedWriter(out.resolve("posterior.tsv"));var set=Files.newBufferedWriter(out.resolve("credible-set.tsv"));
            var ranks=Files.newBufferedWriter(out.resolve("ranks.tsv"))) {
            post.write("rsid\tset_weight\tcausal_posterior\tselected\n");set.write("rsid\n");ranks.write("rsid\trank\n");
            for(var m:r.markers()) {
                String id=locus.axis().get(m.index()).rsid();
                post.write(id+"\t"+m.setWeight()+"\t"+m.causalPosterior()+"\t"+m.selected()+"\n");
                ranks.write(id+"\t"+m.rank()+"\n");
                if(m.selected()) {size++;set.write(id+"\n");}
            }
        }
        try(var hist=Files.newBufferedWriter(out.resolve("count-histogram.tsv"))) {
            hist.write("causal_count\tposterior\n");
            for(int k=0;k<r.countPosterior().size();k++) hist.write(k+"\t"+r.countPosterior().get(k)+"\n");
        }
        Files.writeString(out.resolve("summary.tsv"),"variants\tmax_causal\trho\tgamma\tcredible_set_size\tselected_set_weight\tall_causal_in_set\tall_causal_in_set_given_nonempty\tld_ridge\tconfigurations\tlog_evidence\tpositive_definite_ld\tnear_singular_configurations\n"+
                locus.axis().size()+"\t"+max+"\t"+rho+"\t"+gamma+"\t"+size+"\t"+r.selectedSetWeight()+"\t"+r.allCausalInSet()+"\t"+r.allCausalInSetGivenNonempty()+"\t"+r.addedToDiagonal()+"\t"+r.configurations()+"\t"+r.logEvidence()+"\t"+r.positiveDefiniteLd()+"\t"+r.nearSingularConfigurations()+"\n");
    }
}
