/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Integrated geNorm dispatcher and genuine Bioconductor NormqPCR provider. */
final class GeNormFamily {
    private GeNormFamily() { }
    static final String VERSION="1.58.0";
    private static final String UPSTREAM="""
            genorm rank-normqpcr --input SAMPLES.tsv --scale quantity|log2-quantity [--references IDS.txt] --out NEW
            genorm deltacq-normqpcr --input CQ.tsv --references IDS.txt --reference-mean arithmetic|geometric --out NEW
            Both run Bioconductor NormqPCR 1.58.0 through Rscript. Optional: --rscript PATH, --r-library DIR,
            --timeout-seconds N. Inputs are tab-delimited: sample_id followed by distinct assay columns.
            rank-normqpcr ranks three or more candidate genes using selectHKs(method="geNorm").
            deltacq-normqpcr returns target Cq minus the explicitly selected mean reference Cq.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("help","-h","--help").contains(args[0])) {
            out.print(UPSTREAM);
            GeNormAnalysis.run(new String[]{"rank","--help"},out,err);
            out.println("Legacy standalone mode: genorm --references MATRIX --scale SCALE --reference-count N --out NEW; genorm --verify DIR");
            return 0;
        }
        if (args[0].startsWith("--")) return GeNormCli.run(args,out,err);
        if (Set.of("rank","normalize").contains(args[0])) return GeNormAnalysis.run(args,out,err);
        if (!Set.of("rank-normqpcr","deltacq-normqpcr").contains(args[0])) {
            err.println("FAIL2. Unknown operation. See genorm --help."); return 2;
        }
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(UPSTREAM); return 0;
        }
        try {
            String op=args[0];
            var allowed=new java.util.HashSet<>(Set.of("input","references","out","rscript","r-library","timeout-seconds"));
            allowed.add(op.equals("rank-normqpcr")?"scale":"reference-mean");
            var o=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("genorm",op,o,out,err,(work,m,w)->upstream(op,o,work,m,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See genorm --help."); return 2;
        }
    }

    private static void upstream(String op,Map<String,String> o,Path work,Map<String,Object> m,List<String> w) throws Exception {
        boolean rank=op.equals("rank-normqpcr");
        String key=rank?"scale":"reference-mean";
        String setting=FollowupSupport.required(o,key);
        if (!(rank?Set.of("quantity","log2-quantity"):Set.of("arithmetic","geometric")).contains(setting))
            throw new IOException("Invalid --"+key+". See genorm "+op+" --help");
        int timeout=FollowupSupport.integer(o,"timeout-seconds",3600,1,Integer.MAX_VALUE);
        String rscript=FollowupSupport.executable(o.getOrDefault("rscript","Rscript"));
        Path root=work.getParent(), worker=root.resolve("normqpcr-worker.R"),log=root.resolve("upstream.log");
        var cmd=new ArrayList<>(List.of(rscript,"--vanilla",worker.toAbsolutePath().toString(),
                op,setting,work.toAbsolutePath().toString(),VERSION));
        for (String name:List.of("input","references")) {
            if (rank && name.equals("references") && !o.containsKey(name)) { cmd.add(""); continue; }
            Path file=Path.of(FollowupSupport.required(o,name)).toAbsolutePath().normalize();
            if (!Files.isRegularFile(file) || !Files.isReadable(file))
                throw new VariantScoreAnalysis.Unavailable("Restore the readable --"+name+" file "+file);
            m.put(name+"_sha256",FollowupSupport.hash(file)); cmd.add(file.toString());
        }
        if (o.containsKey("r-library")) {
            Path lib=Path.of(o.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(lib)) throw new VariantScoreAnalysis.Unavailable("Restore --r-library "+lib);
            cmd.add(lib.toString());
        }
        try (var src=GeNormFamily.class.getResourceAsStream("/org/jlinalg/genorm/normqpcr.R")) {
            if (src==null) throw new IOException("Rebuild the CLI with the NormqPCR worker");
            Files.copy(src,worker);
        }
        try {
            m.put("provider","Bioconductor NormqPCR "+VERSION); m.put("worker_sha256",FollowupSupport.hash(worker)); m.put(key,setting);
            ProcessBuilder pb=new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
            pb.environment().put("RGL_USE_NULL","TRUE");
            Process child;
            try { child=pb.start(); } catch (IOException e) {
                throw new VariantScoreAnalysis.Unavailable("Cannot start Rscript. Supply --rscript and --r-library containing NormqPCR "+VERSION);
            }
            try {
                if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("NormqPCR timed out. See upstream.log and --timeout-seconds");
            } finally {
                if (child.isAlive()) {child.descendants().forEach(ProcessHandle::destroyForcibly);child.destroyForcibly();child.waitFor();}
            }
            String last="";
            for (String line:Files.readAllLines(log)) {
                if (!line.isBlank()) last=line.strip();
                if (line.startsWith("WARNING. ")) w.add(line.substring(9));
            }
            if (child.exitValue()==3) throw new VariantScoreAnalysis.Unavailable(last);
            if (child.exitValue()!=0) throw new IOException("NormqPCR exited "+child.exitValue()+". "+last+". See upstream.log");
            List<String> files=rank?List.of("ranking.tsv","mean_m.tsv","variation.tsv","runtime.tsv"):List.of("delta_cq.tsv","runtime.tsv");
            for (String n:files) {
                Path p=work.resolve(n);
                if (!Files.isRegularFile(p)||Files.size(p)==0) throw new IOException("Missing NormqPCR result "+n);
                m.put(n+"_sha256",FollowupSupport.hash(p));
            }
        } finally { Files.deleteIfExists(worker); }
    }
}
