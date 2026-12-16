/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

final class VerifyBamId2Native {
    private VerifyBamId2Native() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        String operation = args.length == 0 ? "" : args[0];
        if (args.length <= 1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            if (!operation.equals("filter"))
                out.println("verifybamid2 likelihood --pileup SAMPLE.Pileup --sites-bed SITES.bed --sites-ud SITES.UD --sites-mu SITES.mu --intended-pcs X,Y --contaminant-pcs X,Y [--alpha 0.03] [--depth-policy source|all] --out NEW");
            if (!operation.equals("likelihood"))
                out.println("verifybamid2 filter (--input COHORT.selfSM | --list FILES.txt) [--threshold 0.03] --out NEW. Exclude raw FREEMIX strictly above the threshold.");
            return 0;
        }
        try {
            Set<String> keys = operation.equals("filter") ? Set.of("input","list","threshold","out")
                    : Set.of("pileup","sites-bed","sites-ud","sites-mu","intended-pcs","contaminant-pcs","alpha","depth-policy","out");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("VerifyBamID2",operation,options,out,err,(dir,manifest,warnings) -> {
                if (operation.equals("filter")) filter(options,dir,manifest,warnings);
                else if (operation.equals("likelihood")) VerifyBamId2Likelihood.evaluate(options,dir,manifest,warnings);
                else throw new IOException("Unknown VerifyBamID2 operation " + operation);
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See verifybamid2 --help.");
            return 2;
        }
    }

    static Path file(Map<String,String> o,String key) throws IOException {
        Path p=Path.of(FollowupSupport.required(o,key));
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Missing --"+key+" file "+p);
        return p;
    }

    private static void filter(Map<String,String> o,Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        if (o.containsKey("input") == o.containsKey("list")) throw new IOException("Supply exactly one of --input and --list");
        BigDecimal threshold = fraction(o.getOrDefault("threshold","0.03"),"threshold");
        var files = new ArrayList<Path>();
        if (o.containsKey("input")) files.add(file(o,"input"));
        else {
            Path list=file(o,"list").toAbsolutePath();
            try (var r=FollowupSupport.textReader(list)) {
                for (String line; (line=r.readLine())!=null;) {
                    if (line.isBlank()) continue;
                    Path path=list.getParent().resolve(line).normalize();
                    if (!Files.isRegularFile(path)) throw new VariantScoreAnalysis.Unavailable("Missing listed .selfSM file "+path);
                    files.add(path);
                }
            }
        }
        if (files.isEmpty()) throw new IOException("Empty .selfSM input list");
        var digests = new LinkedHashMap<String,String>();
        var seen = new HashSet<String>();
        int retain=0, exclude=0, unavailable=0;
        try (var decisions=VariantScoreAnalysis.output(dir,"decisions.tsv","sample","freemix","threshold","decision")) {
            for (Path path:files) {
                digests.put(path.toString(),FollowupSupport.hash(path));
                try (var r=FollowupSupport.textReader(path)) {
                    String header=r.readLine();
                    if (header==null) throw new IOException("Empty estimate table "+path);
                    var h=Arrays.asList(header.split("\t",-1));
                    int id=h.indexOf("#SEQ_ID"), mix=h.indexOf("FREEMIX"), lk0=h.indexOf("FREELK0"),lk1=h.indexOf("FREELK1");
                    if (id<0 || mix<0 || new HashSet<>(h).size()!=h.size() || (lk0<0)!=(lk1<0))
                        throw new IOException("Require unique .selfSM columns #SEQ_ID and FREEMIX, and paired likelihood fields when provided in "+path);
                    for (String line;(line=r.readLine())!=null;) {
                        String[] f=line.split("\t",-1);
                        if (f.length!=h.size() || f[id].isBlank() || !seen.add(f[id])) throw new IOException("Duplicate/blank sample or wrong number of columns in "+path);
                        boolean noFit=lk0>=0 && (missing(f[lk0]) || missing(f[lk1]) ||
                                new BigDecimal(f[lk0]).signum()==0 && new BigDecimal(f[lk1]).signum()==0);
                        String choice;
                        if (missing(f[mix]) || noFit) {choice="unavailable";unavailable++;}
                        else if (fraction(f[mix],"FREEMIX").compareTo(threshold)>0) {choice="exclude";exclude++;}
                        else {choice="retain";retain++;}
                        decisions.printRecord(f[id],f[mix],threshold.toPlainString(),choice);
                    }
                }
            }
        }
        if (seen.isEmpty()) throw new IOException("No .selfSM sample rows supplied");
        if (unavailable>0) warnings.add(unavailable+" rows have unavailable estimates or unsuccessful likelihoods. Review each upstream fit before assigning a QC decision.");
        try (var summary=VariantScoreAnalysis.output(dir,"summary.tsv","samples","retain","exclude","unavailable","threshold")) {
            summary.printRecord(seen.size(),retain,exclude,unavailable,threshold.toPlainString());
        }
        manifest.put("estimate_file_sha256",digests);
        manifest.put("threshold_rule","exclude raw FREEMIX > threshold");
    }

    private static boolean missing(String text) {
        return text.isBlank() || Set.of("na","nan",".","inf","infinity","-inf","-infinity").contains(text.toLowerCase(Locale.ROOT));
    }

    private static BigDecimal fraction(String text,String name) throws IOException {
        try {
            BigDecimal x=new BigDecimal(text);
            if (x.signum()>=0 && x.compareTo(BigDecimal.ONE)<=0) return x;
        } catch(NumberFormatException ignored) { }
        throw new IOException("Require "+name+" between zero and one: "+text);
    }
}
