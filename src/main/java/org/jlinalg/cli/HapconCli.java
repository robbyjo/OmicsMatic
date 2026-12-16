/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

final class HapconCli {
    private HapconCli() {}

    static final String HELP = """
            hapcon estimate --sites ALIGNED.tsv[.gz] --error FLANKING_ERROR --out NEW
              [--jump 300] [--copy-error 0.001] [--grid 20]
            Required TSV columns: pos map ref alt ref_count alt_count contam_alt_freq haplotypes.
            One male non-pseudoautosomal X interval, bp in ascending order, map in Morgans.
            The compact 0/1 string uses a fixed, phased reference-haplotype order at every site.
            Supply the measured flanking discordance; the biallelic error is this value divided by three.
            The native full-memory 0.70 likelihood skips the first covered site's emission.
            estimate.tsv reports the contamination fraction and original-style curvature intervals.
            likelihood.tsv contains a uniform profile from 0 through 0.5 inclusive.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help") || args[0].equals("-h")) {
            out.print(HELP); out.print(HapconPrepare.HELP); out.print(HapconOriginal.HELP);
            return 0;
        }
        String[] tail=Arrays.copyOfRange(args,1,args.length);
        if (args[0].equals("prepare")) return HapconPrepare.run(tail,out,err);
        if (args[0].equals("estimate-original") || args[0].equals("run-original")) return HapconOriginal.run(tail,out,err);
        if (!args[0].equals("estimate")) { err.println("FAIL2. Choose hapcon prepare, estimate or estimate-original."); return 2; }
        if (Arrays.stream(tail).anyMatch(x->x.equals("--help") || x.equals("-h"))) { out.print(HELP); return 0; }
        try {
            var opt=FollowupSupport.options(tail,Set.of("sites","out","error","copy-error","jump","grid"));
            return VariantScoreAnalysis.execute("hapCon","estimate",opt,out,err,(dir,manifest,warnings)->estimate(opt,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See hapcon estimate --help.");
            return 2;
        }
    }

    record Panel(List<HapconModel.Site> sites, int haplotypes, long empty, long refReads, long altReads) {}

    static Panel read(Path path) throws IOException {
        var sites=new ArrayList<HapconModel.Site>();
        long previous=0, empty=0, refReads=0, altReads=0;
        double previousMap=Double.NEGATIVE_INFINITY;
        int width=-1;
        try (var in=EnrichmentDatabase.reader(path)) {
            String header=in.readLine();
            if (header==null) throw new IOException("Empty site table");
            var names=Arrays.asList(header.split("\t",-1));
            if (new HashSet<>(names).size()!=names.size()) throw new IOException("Duplicate input column");
            var mandatory=List.of("pos","map","ref","alt","ref_count","alt_count","contam_alt_freq","haplotypes");
            if (!names.containsAll(mandatory)) throw new IOException("Required columns are "+String.join(", ",mandatory));
            int[] col=mandatory.stream().mapToInt(names::indexOf).toArray();
            String line;
            while ((line=in.readLine())!=null) {
                String[] f=line.split("\t",-1);
                if (f.length!=names.size()) throw new IOException("Wrong number of fields after position "+previous);
                long pos=Long.parseLong(f[col[0]]);
                double map=Double.parseDouble(f[col[1]]);
                int ref=Integer.parseInt(f[col[4]]), alt=Integer.parseInt(f[col[5]]);
                int depth=Math.addExact(ref,alt);
                double af=Double.parseDouble(f[col[6]]);
                if (pos<=previous || !Double.isFinite(map) || map<0 || map<previousMap)
                    throw new IOException("Positions must increase and the Morgan map must be finite, nonnegative and nondecreasing at "+pos);
                String a=f[col[2]],b=f[col[3]];
                if (a.length()!=1 || b.length()!=1 || "ACGT".indexOf(a.charAt(0))<0 || "ACGT".indexOf(b.charAt(0))<0 || a.equals(b))
                    throw new IOException("Expected distinct uppercase REF and ALT bases at "+pos);
                if (ref<0 || alt<0 || !Double.isFinite(af) || af<0 || af>1) throw new IOException("Invalid counts or contaminant ALT frequency at "+pos);
                String h=f[col[7]];
                if (width==-1) width=h.length();
                if (h.length()!=width || width<2) throw new IOException("Expected a fixed panel of at least two phased haplotypes at "+pos);
                long[] bits=new long[(width+63)>>>6];
                int ones=0;
                for (int j=0;j<width;j++) {
                    char bit=h.charAt(j);
                    if (bit=='1') { bits[j>>>6]|=1L<<(j&63); ones++; }
                    else if (bit!='0') throw new IOException("Expected phased 0/1 haplotypes at "+pos);
                }
                previous=pos; previousMap=map;
                if (depth==0) { empty++; continue; }
                refReads=Math.addExact(refReads,ref); altReads=Math.addExact(altReads,alt);
                var marker=new HaprohInference.Marker(pos,map,bits,ones,alt,depth);
                sites.add(HapconModel.Site.of(marker,af));
            }
        }
        return new Panel(sites,width,empty,refReads,altReads);
    }

    private static Object number(double value) { return Double.isFinite(value)?value:"NA"; }

    private static void estimate(Map<String,String> opt, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path path=Path.of(FollowupSupport.required(opt,"sites"));
        double measured=Double.parseDouble(FollowupSupport.required(opt,"error"));
        double copy=Double.parseDouble(opt.getOrDefault("copy-error","0.001"));
        double jump=Double.parseDouble(opt.getOrDefault("jump","300"));
        int intervals=Integer.parseInt(opt.getOrDefault("grid","20"));
        if (!Double.isFinite(measured) || measured<0 || measured>1) throw new IOException("--error must be a measured fraction in [0,1]");
        double effective=measured==0 ? .001 : measured;
        Panel panel=read(path);
        if (panel.sites.size()<2) throw new VariantScoreAnalysis.Unavailable("At least two covered male-X sites are needed; the first initializes the haplotype prior");
        var model=new HapconModel(panel.sites,panel.haplotypes,effective/3,copy,jump);
        var fit=model.fit(intervals);
        try (var out=VariantScoreAnalysis.output(dir,"estimate.tsv","contamination","lower95","upper95","log_likelihood","status",
                "covered_sites","emitting_sites","zero_depth_sites","haplotypes","ref_reads","alt_reads","flanking_error",
                "applied_flanking_error","biallelic_error","copy_error","jump_per_morgan","negative_loglik_curvature")) {
            out.printRecord(number(fit.contamination()),number(fit.lower95()),number(fit.upper95()),fit.logLikelihood(),fit.status(),
                    panel.sites.size(),panel.sites.size()-1,panel.empty,panel.haplotypes,panel.refReads,panel.altReads,measured,
                    effective,effective/3,copy,jump,number(fit.curvature()));
        }
        try (var out=VariantScoreAnalysis.output(dir,"likelihood.tsv","contamination","log_likelihood")) {
            for (int i=0;i<fit.x().length;i++) out.printRecord(fit.x()[i],fit.profile()[i]);
        }
        manifest.put("engine","native-java"); manifest.put("haproh_release","0.70");
        manifest.put("sites_sha256",FollowupSupport.hash(path)); manifest.put("status",fit.status());
        if (measured==0) warnings.add("Zero flanking discordance uses the source fallback of 0.001 before division by three.");
        if (copy!=.001) warnings.add("The native model uses the requested miscopy probability. Standard 0.70 full-memory runs cache 0.001 at initialization.");
        if (fit.status().equals("uninformative")) warnings.add("The likelihood profile is flat. Contamination and its interval are unidentified.");
        else if (!Double.isFinite(fit.lower95())) warnings.add("The local curvature or boundary calculation does not define a confidence interval.");
        else if (fit.lower95()<0 || fit.upper95()>.5) warnings.add("The source-style local uncertainty interval extends beyond the fitted range [0,0.5].");
    }
}
