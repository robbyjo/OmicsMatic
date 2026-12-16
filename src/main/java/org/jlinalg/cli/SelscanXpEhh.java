/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class SelscanXpEhh {
    private SelscanXpEhh() {}
    static final String HELP="""
            selscan xpehh --vcf POP1.vcf[.gz] --vcf-ref POP2.vcf[.gz] --out NEW
              Supply --map CHR_ID_GENETIC_POSITION_BP.map or --pmap true (distances in bp).
              [--unphased false] [--alt false] [--trunc-ok false] [--cutoff 0.05]
              [--max-gap 200000] [--gap-scale 20000] [--max-extend 1000000]
              Two matched biallelic diploid panels on one chromosome. Score = log10(iHH1/iHH2).
              xpehh.tsv contains reported loci; loci.tsv explains each integration outcome.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length<2 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of(
                    "vcf","vcf-ref","out","map","pmap","unphased","alt","trunc-ok","cutoff","max-gap","gap-scale","max-extend"));
            return VariantScoreAnalysis.execute("selscan","xpehh",options,out,err,(dir,m,w)->scan(options,dir,m,w));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See selscan xpehh --help."); return 2;
        }
    }

    private static void scan(Map<String,String> o,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        boolean physical=FollowupSupport.bool(o,"pmap",false),unphased=FollowupSupport.bool(o,"unphased",false);
        Path first=Path.of(FollowupSupport.required(o,"vcf")), second=Path.of(FollowupSupport.required(o,"vcf-ref"));
        Path map=physical?null:Path.of(FollowupSupport.required(o,"map"));
        if (physical && o.containsKey("map")) warnings.add("Physical-map mode uses population 1 VCF positions and IDs. The supplied map is ignored.");
        double cutoff=FollowupSupport.number(o,"cutoff",0.05);
        if (!(cutoff>0 && cutoff<1)) throw new IOException("Cutoff must be strictly between zero and one");
        var opts=new SelscanIntegration.Options(cutoff,
                FollowupSupport.integer(o,"max-gap",200000,1,Integer.MAX_VALUE),
                FollowupSupport.integer(o,"gap-scale",20000,1,Integer.MAX_VALUE),
                FollowupSupport.integer(o,"max-extend",1000000,Integer.MIN_VALUE,Integer.MAX_VALUE),
                FollowupSupport.bool(o,"trunc-ok",false),FollowupSupport.bool(o,"alt",false));
        var panel=SelscanPanel.read(first,second,map,unphased);
        var integrator=new SelscanIntegration(panel,opts);
        var reasons=new LinkedHashMap<String,Integer>();
        int truncated=0,extended=0;
        try (var scores=Files.newBufferedWriter(dir.resolve("xpehh.tsv"));
             var audit=Files.newBufferedWriter(dir.resolve("loci.tsv"))) {
            scores.write("id\tpos\tgpos\tp1\tihh1\tp2\tihh2\txpehh\n");
            audit.write("id\tpos\tstatus\tleft_stop\tleft_bp\tright_stop\tright_bp\n");
            for (int i=0;i<panel.sites.size();i++) {
                var site=panel.sites.get(i); var fit=integrator.fit(i,unphased);
                audit.write(site.id()+"\t"+site.bp()+"\t"+fit.status()+"\t"+fit.left().stop()+"\t"+
                        panel.sites.get(fit.left().end()).bp()+"\t"+fit.right().stop()+"\t"+
                        panel.sites.get(fit.right().end()).bp()+"\n");
                reasons.merge(fit.status(),1,Integer::sum);
                if (!fit.status().equals("reported")) continue;
                if (fit.left().stop().equals("edge") || fit.right().stop().equals("edge")) truncated++;
                if (fit.left().stop().equals("max_extend") || fit.right().stop().equals("max_extend")) extended++;
                scores.write(site.id()+"\t"+site.bp()+"\t"+site.map()+"\t"+site.freq1()+"\t"+fit.first()+"\t"+
                        site.freq2()+"\t"+fit.second()+"\t"+Math.log10(fit.first()/fit.second())+"\n");
            }
        }
        int reported=reasons.getOrDefault("reported",0);
        if (reported<panel.sites.size()) warnings.add("Reported "+reported+" of "+panel.sites.size()+" loci. See loci.tsv for edge, gap or zero integral exclusions.");
        if (truncated>0) warnings.add("Retained "+truncated+" boundary-truncated loci under --trunc-ok true.");
        manifest.put("vcf_sha256",FollowupSupport.hash(first));manifest.put("reference_vcf_sha256",FollowupSupport.hash(second));
        if (map!=null) manifest.put("map_sha256",FollowupSupport.hash(map));
        manifest.put("chromosome",panel.chromosome);manifest.put("distance_units",physical?"bp":"input genetic map units");
        manifest.put("population1_units",panel.units1);manifest.put("population2_units",panel.units2);
        manifest.put("ehh_unit",unphased?"diploid genotype":"haplotype");
        manifest.put("source_version","2.0.0");manifest.put("input_loci",panel.sites.size());
        manifest.put("status_counts",reasons);manifest.put("reported_edge_truncated",truncated);
        manifest.put("reported_max_extension_reached",extended);
    }
}
