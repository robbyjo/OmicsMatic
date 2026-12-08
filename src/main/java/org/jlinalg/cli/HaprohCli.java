/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.HaprohInference.*;

final class HaprohCli {
    private HaprohCli() {}
    static final String HELP="""
        haproh infer --iid ID --chrom N --out NEW
            (--target EIGENSTRAT_PREFIX --reference CHROMOSOME.hdf5 --meta META.tsv | --panel ALIGNED.tsv[.gz])
            [--mode haploid|diploid|readcounts] [--error 0.01] [--reference-error 0]
            [--roh-in 1 --roh-out 20 --roh-jump 300 --initial-copy 0.0001]
            EIGENSTRAT options: --seed 0 --random-allele true --n-ref 2504 --diploid-ref true --exclude-pops POP1,POP2
            Accepts text or packed EIGENSTRAT trios. Supply one autosomal group per run. Seeded phase
            selection uses the NumPy RandomState convention. Reference metadata must match HDF5 sample order.
            Aligned TSV columns: pos (bp), map (Morgans), ref, alt, target, haplotypes. Each haplotypes
            field is a 0/1 string in consistent reference order. Target is an ALT allele or diploid ALT
            dosage. For readcounts, replace target with ref_count and alt_count. With EIGENSTRAT,
            readcounts mode represents the two called alleles as two observations.
            Writes per-marker posterior0.csv (source precision), full-precision markers.tsv and roh.csv.
            Run haproh segments --help for shared block-calling options.
        """;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("help","--help","-h").contains(args[0])) {
            out.print(HELP); out.print(HaprohOriginal.HELP); out.print(HaprohPostCli.HELP); return 0;
        }
        String op=args[0];
        String[] rest=Arrays.copyOfRange(args,1,args.length);
        if (op.equals("original")) return HaprohOriginal.run(rest,out,err);
        if (Set.of("segments","summarize","population-size").contains(op)) return HaprohPostCli.run(op,rest,out,err);
        if (!op.equals("infer")) { err.println("FAIL2. Unknown haproh command. See haproh --help."); return 2; }
        if (rest.length==1 && Set.of("--help","-h").contains(rest[0])) { out.print(HELP); return 0; }
        try {
            var allowed=new HashSet<>(HaprohSegments.OPTIONS);
            allowed.addAll(List.of("panel","target","reference","meta","out","mode","iid","chrom","error","reference-error",
                    "roh-in","roh-out","roh-jump","initial-copy","seed","random-allele","diploid-ref","exclude-pops","n-ref"));
            var opts=FollowupSupport.options(rest,allowed);
            return VariantScoreAnalysis.execute("hapROH",op,opts,out,err,(dir,manifest,warnings)->infer(opts,dir,manifest));
        } catch (IllegalArgumentException e) { err.println("FAIL2. "+e.getMessage()+". See haproh infer --help."); return 2; }
    }

    private static void infer(Map<String,String> opts,Path out,Map<String,Object> manifest) throws IOException {
        String iid=FollowupSupport.required(opts,"iid"), chrom=FollowupSupport.required(opts,"chrom");
        if (iid.contains("\n") || iid.contains("\r") || iid.contains("\t") || !chrom.matches("(?:[1-9]|1[0-9]|2[0-2])"))
            throw new IOException("Supply a single-line IID and an autosomal chromosome 1 through 22");
        Mode mode=Mode.valueOf(opts.getOrDefault("mode","haploid").toUpperCase(Locale.ROOT));
        var p=new Parameters(FollowupSupport.number(opts,"roh-in",1),FollowupSupport.number(opts,"roh-out",20),
                FollowupSupport.number(opts,"roh-jump",300),FollowupSupport.number(opts,"error",.01),
                FollowupSupport.number(opts,"reference-error",0),FollowupSupport.number(opts,"initial-copy",1e-4));
        var paths=new LinkedHashMap<String,Path>();
        boolean panelInput=opts.containsKey("panel");
        if (panelInput) {
            for (String key:List.of("target","reference","meta","seed","random-allele","diploid-ref","exclude-pops","n-ref"))
                if (opts.containsKey(key)) throw new IOException("--"+key+" applies only to EIGENSTRAT/reference input");
            paths.put("panel",Path.of(opts.get("panel")));
        } else {
            String prefix=FollowupSupport.required(opts,"target");
            for (String ext:List.of("geno","snp","ind")) paths.put(ext,Path.of(prefix+"."+ext));
            paths.put("reference",Path.of(FollowupSupport.required(opts,"reference")));
            paths.put("meta",Path.of(FollowupSupport.required(opts,"meta")));
        }
        var hashes=new LinkedHashMap<String,String>();
        for (var input:paths.entrySet()) hashes.put(input.getKey(),FollowupSupport.hash(input.getValue()));
        manifest.put("input_sha256",hashes);
        var settings=HaprohSegments.settings(opts);
        Panel panel=panelInput ? HaprohPanel.read(paths.get("panel"),mode)
                : HaprohReference.read(paths.get("reference"),paths.get("meta"),opts,mode,manifest);
        Result result=HaprohInference.infer(panel,mode,p);
        int n=panel.markers().size();
        long[] pos=new long[n];
        double[] map=new double[n], post=new double[n];
        try (var pp=Files.newBufferedWriter(out.resolve("posterior0.csv")); var mp=Files.newBufferedWriter(out.resolve("map.csv"));
             var bp=Files.newBufferedWriter(out.resolve("pos.csv")); var full=VariantScoreAnalysis.output(out,"markers.tsv","pos","map","posterior0","p_roh")) {
            for (int i=0;i<n;i++) {
                Marker marker=panel.markers().get(i); pos[i]=marker.position();
                String posterior=String.format(Locale.ROOT,"%.6f",result.posterior0()[i]);
                String morgan=String.format(Locale.ROOT,"%.8f",marker.map());
                pp.write(posterior); pp.write('\n'); mp.write(morgan); mp.write('\n'); bp.write(Long.toString(pos[i])); bp.write('\n');
                post[i]=Double.parseDouble(posterior); map[i]=Double.parseDouble(morgan);
                full.printRecord(pos[i],marker.map(),result.posterior0()[i],1-result.posterior0()[i]);
            }
        }
        HaprohSegments.write(out.resolve("roh.csv"),HaprohSegments.call(post,map,pos,iid,chrom,settings));
        for (var input:paths.entrySet())
            if (!hashes.get(input.getKey()).equals(FollowupSupport.hash(input.getValue()))) throw new IOException("Input changed during inference: "+input.getKey());
        manifest.put("reference_implementation","hapROH 0.70"); manifest.put("emission",mode.toString());
        manifest.put("reference_haplotypes",panel.haplotypes()); manifest.put("markers",n);
        manifest.put("roh_in",p.rohIn()); manifest.put("roh_out",p.rohOut()); manifest.put("roh_jump",p.rohJump());
        manifest.put("error",p.error()); manifest.put("reference_error",p.referenceError()); manifest.put("initial_copy",p.initialCopy());
        manifest.put("log_likelihood",result.logLikelihood());
    }
}
