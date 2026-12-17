/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Quantitative contact scores and exact across-run consensus from P003. */
final class ChiaLoopsCli {
    private ChiaLoopsCli() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                chia-loops score --input fitted.tsv --out NEW
                chia-loops call --input counts.bedpe --program ChiaSig --grid paired|factorial
                                [--timeout 3600] --out NEW
                score computes native single-pair probabilities given fitted expectations.
                call needs ChiaSig 0.93 and headerless intrachromosomal BEDPE counts.
                Choose how the two count cutoffs vary. See docs/literature/chia-loops.md.
                Missing input or optional program skips (3). Invalid data or failed runs exit 2.
                """);
            return 0;
        }
        try {
            boolean scoring=args[0].equals("score");
            if (!scoring && !args[0].equals("call")) throw new IOException("Choose call or score");
            var opts=options(Arrays.copyOfRange(args,1,args.length),scoring?Set.of("input","out"):
                    Set.of("input","out","program","grid","timeout"));
            return execute("chia-loops",args[0],opts,out,err,(dir,m,w)->{
                Path file=Path.of(required(opts,"input")).toAbsolutePath().normalize();
                if (!Files.isRegularFile(file)) throw new Unavailable("Supply a readable --input file");
                String sha=hash(file);
                m.put("input_sha256",sha);
                if (scoring) scorePairs(file,dir,w);
                else call(file,dir,opts,m,w);
                if (!hash(file).equals(sha)) throw new IOException("Input changed during calculation");
            });
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See chia-loops --help.");
            return 2;
        }
    }

    // Ratio of adjacent Fisher noncentral hypergeometric masses.
    static double ratio(int k,int a,int b,int n,double odds) {
        return odds*((double)(a-k)/(k+1))*((double)(b-k)/(n-a-b+k+1));
    }

    static double tail(int k,int a,int b,int n,double odds) throws IOException {
        int low=Math.max(0,a-(n-b)), high=Math.min(a,b);
        if (n<1 || a<0 || b<0 || a>n || b>n || k<low || k>high || !Double.isFinite(odds) || odds<=0)
            throw new IOException("Inconsistent count margins or odds");
        if (k==low) return 1;
        int left=low,right=high;
        while (left<right) {
            int mid=left+(right-left)/2;
            if (ratio(mid,a,b,n,odds)>1) left=mid+1;
            else right=mid;
        }
        // Normalize relative to the mode. Sum the upper tail directly.
        double total=1,sum=k<=left?1:0,p=1;
        for (int i=left-1;i>=low;i--) {
            p/=ratio(i,a,b,n,odds);
            if (p==0) break;
            total+=p;
            if (i>=k) sum+=p;
        }
        p=1;
        for (int i=left;i<high;i++) {
            p*=ratio(i,a,b,n,odds);
            if (p==0) break;
            total+=p;
            if (i+1>=k) sum+=p;
        }
        return sum/total;
    }

    static void scorePairs(Path file,Path dir,List<String> warnings) throws IOException {
        var ids=new HashSet<String>();
        int degenerate=0,zeros=0;
        try (var r=textReader(file);
             var writer=output(dir,"scores.tsv","id","odds","p","status")) {
            if (!"id\tcount\tleft\tright\ttotal\texpected\texpected_left\texpected_right\texpected_total".equals(r.readLine()))
                throw new IOException("Use the nine fitted columns documented in chia-loops.md");
            for (String s;(s=r.readLine())!=null;) {
                String[] v=s.split("\t",-1);
                if (v.length!=9 || v[0].isBlank() || !ids.add(v[0])) throw new IOException("Missing or duplicate fitted pair");
                int k=Integer.parseInt(v[1]),a=Integer.parseInt(v[2]),b=Integer.parseInt(v[3]),n=Integer.parseInt(v[4]);
                float x=(float)finite(v[5],"expected"),l=(float)finite(v[6],"expected_left");
                float h=(float)finite(v[7],"expected_right"),t=(float)finite(v[8],"expected_total");
                if (n<=0 || n>Integer.MAX_VALUE/2 || k<0 || a<k || b<k || (long)a+b-k>n ||
                        !(x>=0 && l>=x && h>=x && t>=Math.max(l,h) && l-x<=t-h+Math.ulp(t)*2 && Float.isFinite(t)))
                    throw new IOException("Check observed and expected pair counts and undoubled totals for "+v[0]);
                x=Math.max(1e-20f,x);
                float den=(l-x)*(h-x);
                if (den<=1e-20) {
                    writer.printRecord(v[0],"NA",1,"degenerate");
                    degenerate++;
                } else {
                    float omega=x*(2*t-l-h+x)/den;
                    if (!Float.isFinite(omega) || !Float.isFinite(den)) throw new IOException("Overflow for "+v[0]);
                    double odds=Math.max(0.1,omega);
                    double p=tail(k,a,b,2*n,odds);
                    if (p==0) zeros++;
                    writer.printRecord(v[0],odds,p,p==0?"underflow":omega<0.1?"floor":"ok");
                }
            }
        }
        if (ids.isEmpty()) throw new IOException("Supply fitted pair counts");
        if (degenerate>0) warnings.add(degenerate+" rows had a degenerate expectation denominator. Review the fitted margins. P set to 1.");
        if (zeros>0) warnings.add(zeros+" tails underflowed. Review with higher precision before comparing these probabilities.");
    }

    record Anchor(String chromosome,int start,int end) {
        int midpoint() {return (start+end)/2;}
        String key() {return chromosome+":"+midpoint();}
    }
    record Pair(Anchor a,Anchor b) {
        int distance() {return b.midpoint()-a.midpoint();}
        String bed() {
            return a.chromosome+"\t"+a.start+"\t"+a.end+"\t"+b.chromosome+"\t"+b.start+"\t"+b.end;
        }
    }
    record Setting(int maximum,int refinement,int cutoff) {
        String label() {return maximum+"-"+refinement+"-"+cutoff;}
    }

    static List<Setting> grid(String choice) throws IOException {
        if (!choice.equals("paired") && !choice.equals("factorial"))
            throw new IOException("Select paired or factorial for --grid");
        var settings=new ArrayList<Setting>();
        for (int maximum:new int[]{1000000,2000000,4000000})
            for (int refinement=2;refinement<=3;refinement++)
                for (int count=2;count<=3;count++)
                    if (choice.equals("factorial") || refinement==count)
                        settings.add(new Setting(maximum,refinement,count));
        return settings;
    }

    static Anchor anchor(String[] v,int i) throws IOException {
        int start=Integer.parseInt(v[i+1]),end=Integer.parseInt(v[i+2]);
        if (start<0 || end<=start || (long)start+end>Integer.MAX_VALUE || !v[i].matches("[a-zA-Z0-9_.-]+"))
            throw new IOException("Use a chromosome name and valid integer anchor coordinates");
        return new Anchor(v[i],start,end);
    }

    static Pair pair(String[] v) throws IOException {
        if (v.length!=7) throw new IOException("Use seven headerless BEDPE columns");
        Anchor a=anchor(v,0),b=anchor(v,3);
        if (!a.chromosome.equals(b.chromosome) || b.midpoint()<=a.midpoint())
            throw new IOException("Supply same-chromosome contacts with strictly increasing midpoints");
        return new Pair(a,b);
    }

    static Map<Pair,Integer> prepare(Path file,Path dest) throws IOException {
        var counts=new LinkedHashMap<Pair,Integer>();
        var anchors=new HashMap<String,Anchor>();
        var totals=new HashMap<String,Long>();
        try (var r=textReader(file);var w=Files.newBufferedWriter(dest)) {
            for (String s;(s=r.readLine())!=null;) {
                String[] v=s.strip().split("\\s+");
                Pair p=pair(v);
                for (Anchor a:List.of(p.a,p.b)) {
                    Anchor seen=anchors.putIfAbsent(a.key(),a);
                    if (seen!=null && !a.equals(seen))
                        throw new IOException("Distinct anchors share midpoint "+a.key()+". Resolve upstream before calling");
                }
                int count=Integer.parseInt(v[6]);
                if (count<=0 || counts.put(p,count)!=null) throw new IOException("Require unique pairs with positive integer counts");
                if (totals.merge(p.a.chromosome,(long)count,Long::sum)>Integer.MAX_VALUE/2)
                    throw new IOException("Chromosome total exceeds the upstream signed count range");
                w.write(p.bed()+"\t"+count+"\n");
            }
        }
        if (counts.isEmpty()) throw new IOException("Empty contact file");
        return counts;
    }

    static Map<Pair,Double> readCalls(Path file,Map<Pair,Integer> input,Setting setting) throws IOException {
        var result=new HashMap<Pair,Double>();
        try (var r=Files.newBufferedReader(file)) {
            for (String s;(s=r.readLine())!=null;) {
                String[] v=s.strip().split("\\s+");
                Pair pair=pair(v);
                double p=finite(v[6],"P");
                if (!input.containsKey(pair) || input.get(pair)<setting.cutoff || p<0 || p>1 ||
                        pair.distance()<8000 || pair.distance()>setting.maximum || result.put(pair,p)!=null)
                    throw new IOException("Unrecognized, repeated or out-of-range call in "+setting.label());
            }
        }
        return result;
    }

    static String invoke(List<String> args,Path dir,Path output,Path log,int seconds) throws Exception {
        var builder=new ProcessBuilder(args).directory(dir.toFile()).redirectOutput(output.toFile()).redirectError(log.toFile());
        builder.environment().put("LC_ALL","C");
        Process child=builder.start();
        try {
            child.getOutputStream().close();
            if (!child.waitFor(seconds,TimeUnit.SECONDS))
                throw new IOException("ChiaSig timed out. Check the matrix size or increase --timeout");
        } finally {
            if (child.isAlive()) child.destroyForcibly().waitFor();
        }
        if (Files.size(log)>1000000) throw new IOException("Excessive ChiaSig diagnostics. Check the binary and input");
        String diag=Files.readString(log).strip();
        if (child.exitValue()!=0 || diag.toLowerCase(Locale.ROOT).contains("error:"))
            throw new IOException("ChiaSig exit "+child.exitValue()+". Check the executable and contacts. "+
                    diag.substring(0,Math.min(280,diag.length())));
        return diag;
    }

    static double threshold(String diagnostic,String stage) throws IOException {
        var pattern=Pattern.compile("(?m)^# "+stage+" P-value cutoff: (\\S+)\\. FDR<=(\\S+)\\s*$");
        var found=pattern.matcher(diagnostic);
        if (!found.find()) throw new IOException("ChiaSig 0.93 did not report its "+stage+" cutoff");
        double p=finite(found.group(1),"P cutoff"),fdr=finite(found.group(2),"FDR");
        if (p<0 || p>1 || fdr<0 || found.find()) throw new IOException("Ambiguous ChiaSig diagnostics");
        return p;
    }

    static void call(Path file,Path dir,Map<String,String> opts,Map<String,Object> manifest,List<String> w) throws Exception {
        String kind=required(opts,"grid");
        var settings=grid(kind);
        int timeout=integer(opts,"timeout",3600,1,86400);
        Path matrix=dir.resolve("contacts.bedpe");
        var counts=prepare(file,matrix);
        if (!opts.containsKey("program")) throw new Unavailable("Supply --program with the ChiaSig 0.93 executable");
        Path exe=Path.of(required(opts,"program")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(exe) || !Files.isExecutable(exe)) throw new Unavailable("Install ChiaSig 0.93 and provide its executable via --program");
        String sha=hash(exe),snapshot=hash(matrix);
        Path version=dir.resolve("version.txt");
        String diagnostic=invoke(List.of(exe.toString(),"--version"),dir,version,dir.resolve("version.log"),30);
        String text=Files.readString(version)+"\n"+diagnostic;
        if (!Pattern.compile("(?i)\\bversion\\s*:?\\s*0\\.93\\b").matcher(text).find())
            throw new IOException("Expected ChiaSig 0.93. Check --program and its --version output");
        manifest.put("executable_sha256",sha);
        manifest.put("grid",kind);
        manifest.put("runs",settings.size());
        manifest.put("normalized_contacts_sha256",snapshot);
        manifest.put("fixed_arguments","-m 8000 -S 4 -s 6 -A 0.01 -a 0.1 -n 1000");
        var support=new HashMap<Pair,Integer>();
        var worst=new HashMap<Pair,Double>();
        try (var runs=output(dir,"runs.tsv","maximum","refinement","cutoff","mask_p","final_p","calls","sha256")) {
            for (Setting setting:settings) {
                Path bed=dir.resolve(setting.label()+".bedpe");
                var args=List.of(exe.toString(),"-m","8000","-S","4","-s","6","-A","0.01","-a","0.1","-n","1000",
                        "-M",""+setting.maximum,"-C",""+setting.refinement,"-c",""+setting.cutoff,"contacts.bedpe");
                String diag=invoke(args,dir,bed,dir.resolve(setting.label()+".log"),timeout);
                double mask=threshold(diag,"Masking"),finalP=threshold(diag,"Refined");
                if (!hash(exe).equals(sha) || !hash(matrix).equals(snapshot))
                    throw new IOException("Executable or counts changed between runs");
                var result=readCalls(bed,counts,setting);
                runs.printRecord(setting.maximum,setting.refinement,setting.cutoff,mask,finalP,result.size(),hash(bed));
                for (var row:result.entrySet()) {
                    if (row.getValue()>finalP) throw new IOException("Call exceeds reported threshold for "+setting.label());
                    support.merge(row.getKey(),1,Integer::sum);
                    worst.merge(row.getKey(),row.getValue(),Math::max);
                }
            }
        }
        Files.delete(matrix);
        int retained=0;
        try (var report=output(dir,"support.tsv","chr1","start1","end1","chr2","start2","end2","count","support","runs","worst_p");
             var stable=Files.newBufferedWriter(dir.resolve("consensus.bedpe"))) {
            for (var entry:counts.entrySet()) {
                Pair p=entry.getKey();
                if (!support.containsKey(p)) continue;
                report.printRecord(p.a.chromosome,p.a.start,p.a.end,p.b.chromosome,p.b.start,p.b.end,
                        entry.getValue(),support.get(p),settings.size(),worst.get(p));
                if (support.get(p)==settings.size()) {
                    stable.write(p.bed()+"\t"+entry.getValue()+"\n");
                    retained++;
                }
            }
        }
        manifest.put("retained",retained);
        manifest.put("union",support.size());
        if (retained==0) w.add("No pair passed every setting. Review the upstream thresholds and contact coverage.");
    }
}
