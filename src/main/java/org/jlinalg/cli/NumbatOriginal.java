/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Runs the unmodified Numbat R package and retains its original iteration products. */
final class NumbatOriginal {
    static final String HELP = """
        numbat original --counts genes-by-cells.rds --reference genes-by-celltypes.rds
          --alleles phased.tsv.gz --out NEW [--genome hg38|hg19]
          [--max-iter 2 --cores 1 --nni-cores 1 --seed 0 --min-cells 50 --min-llr 5
           --max-entropy 0.5 --transition-prob 0.00001 --gamma 20 --plot true
           --check-convergence false --rscript FILE --r-library DIR --timeout-seconds 86400]
          Counts are raw integer UMIs. Reference values are normalized diploid expression.
          Matrices accept named RDS or TSV[.gz] with gene identifiers in column one.
          Allele TSV[.gz] or RDS requires cell,snp_id,CHROM,POS,cM,REF,ALT,AD,DP,GT.
          Full run_numbat 1.4.2 products are under original/. Read fit-status.tsv for completion.
        """;
    private static final Set<String> OPTIONS = Set.of("counts","reference","alleles","out","genome","max-iter",
        "cores","nni-cores","seed","min-cells","min-llr","max-entropy","transition-prob","gamma","plot",
        "check-convergence","rscript","r-library","timeout-seconds");
    private static final Path PREFIX = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","numbat","1.4.2");
    private NumbatOriginal() {}

    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        if (args.length==1 && args[0].equals("--help")) { out.print(HELP); return 0; }
        try {
            if (!op.equals("original")) throw new IllegalArgumentException("Use numbat original");
            Map<String,String> options=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("Numbat",op,options,out,err,
                (work,manifest,warnings)->analyze(options,work,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". See numbat original --help.");
            return 2;
        }
    }

    static Map<String,String> settings(Map<String,String> opts) {
        var values=new LinkedHashMap<String,String>();
        String build=opts.getOrDefault("genome","hg38");
        if (!Set.of("hg19","hg38").contains(build)) throw new IllegalArgumentException("Use human genome hg19 or hg38");
        values.put("genome",build);
        int cores=FollowupSupport.integer(opts,"cores",1,1,Integer.MAX_VALUE);
        values.put("cores",String.valueOf(cores));
        values.put("nni-cores",String.valueOf(FollowupSupport.integer(opts,"nni-cores",cores,1,Integer.MAX_VALUE)));
        values.put("max-iter",String.valueOf(FollowupSupport.integer(opts,"max-iter",2,1,Integer.MAX_VALUE)));
        values.put("min-cells",String.valueOf(FollowupSupport.integer(opts,"min-cells",50,1,Integer.MAX_VALUE)));
        values.put("seed",String.valueOf(FollowupSupport.integer(opts,"seed",0,0,Integer.MAX_VALUE)));
        for (String key : List.of("min-llr","max-entropy","transition-prob","gamma")) {
            double fallback=switch (key) {case "min-llr" -> 5; case "max-entropy" -> 0.5; case "gamma" -> 20; default -> 1e-5;};
            double v=FollowupSupport.number(opts,key,fallback);
            if (!Double.isFinite(v) || v<0 || (key.equals("max-entropy") && v>1) ||
                (key.equals("transition-prob") && (v<=0 || v>=1)) || (key.equals("gamma") && v==0))
                throw new IllegalArgumentException("Invalid --"+key+". Check the Numbat model parameter range");
            values.put(key,String.valueOf(v));
        }
        values.put("plot",String.valueOf(FollowupSupport.bool(opts,"plot",true)));
        values.put("check-convergence",String.valueOf(FollowupSupport.bool(opts,"check-convergence",false)));
        return values;
    }

    private static Path input(Map<String,String> opts,String key) throws IOException {
        Path p=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p) || !Files.isReadable(p)) throw new NoSuchFileException("--"+key+" "+p);
        if (Files.size(p)==0) throw new IOException("Empty --"+key+". Restore the complete input");
        return p.toRealPath();
    }

    private static String interpreter(Map<String,String> opts) throws IOException {
        if (opts.containsKey("rscript")) {
            Path p=Path.of(opts.get("rscript")).toAbsolutePath().normalize();
            if (!Files.isRegularFile(p) || !Files.isExecutable(p))
                throw new VariantScoreAnalysis.Unavailable("Install R and Numbat 1.4.2, then supply an executable --rscript");
            return p.toString();
        }
        Path preferred=PREFIX.resolve("bin/Rscript");
        return Files.isExecutable(preferred) ? preferred.toString() : "Rscript";
    }
    private static void analyze(Map<String,String> opts,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        var params=settings(opts);
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        String exe=interpreter(opts);
        var argv=new ArrayList<>(List.of(exe,"--vanilla"));
        Path script=work.resolve("run.R"), log=work.getParent().resolve("caller.log");
        argv.add(script.toString());
        argv.add(work.toString());
        for (String key:List.of("counts","reference","alleles")) {
            Path p=input(opts,key);
            argv.add("--"+key); argv.add(p.toString()); manifest.put(key+"_sha256",FollowupSupport.hash(p));
        }
        for (var kv:params.entrySet()) { argv.add("--"+kv.getKey()); argv.add(kv.getValue()); }
        manifest.put("parameters",params);manifest.put("rscript",exe);manifest.put("package_release","1.4.2");
        var pb=new ProcessBuilder(argv).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        if (opts.containsKey("r-library")) {
            Path lib=Path.of(opts.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(lib)) throw new VariantScoreAnalysis.Unavailable("Restore the selected --r-library directory containing Numbat 1.4.2");
            pb.environment().put("R_LIBS_USER",lib.toString());
        }
        for (String key:List.of("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS")) pb.environment().put(key,"1");
        try (var driver=NumbatOriginal.class.getResourceAsStream("/org/jlinalg/numbat/run.R")) {
            if (driver==null) throw new IOException("The packaged Numbat driver is missing. Restore the complete OmicsMatic JAR");
            Files.copy(driver,script);
        }
        int rc;
        try { rc=execute(pb,timeout); } finally { Files.deleteIfExists(script); }
        if (rc!=0) {
            Path diag=work.resolve("diagnostic.txt");
            String msg="The R process exited "+rc+". Inspect private caller.log for dependency, memory and input errors";
            if (Files.isRegularFile(diag)) {
                try (var lines=Files.lines(diag)) {msg=lines.findFirst().orElse(msg);}
            }
            Path upstream=work.resolve("original/log.txt");
            if (Files.isRegularFile(upstream)) Files.copy(upstream,work.getParent().resolve("failed-upstream.log"));
            if (rc==3) throw new VariantScoreAnalysis.Unavailable(msg);
            throw new IOException(msg);
        }
        String status=checkStatus(work);
        Path report=work.resolve("upstream-warnings.txt");
        if (!Files.isRegularFile(report)) throw new IOException("The original driver did not finish its warning and result checks");
        for (String line:Files.readAllLines(report)) if (!line.isBlank()) warnings.add("WARNING. "+line);
        Files.delete(report);
        var logged=scientificWarnings(work.resolve("original/log.txt"));
        logged.forEach((description,count)->warnings.add("WARNING. Original Numbat logged this condition "+count+
            (count==1?" time. ":" times. ")+description+" See original/log.txt."));
        manifest.put("original_logged_warning_counts",logged);
        manifest.put("fit_reportability",status);
    }

    static Map<String,Integer> scientificWarnings(Path log) throws IOException {
        var counts=new LinkedHashMap<String,Integer>();
        try (var in=Files.newBufferedReader(log)) {
            String line;
            while ((line=in.readLine())!=null) {
                if (!line.startsWith("WARN [") && !line.startsWith("ERROR [")) continue;
                String message;
                if (line.contains("No balanced segments, using all segments as baseline"))
                    message="No balanced segments were found. All segments supplied the baseline. Review the segment-level CNV evidence.";
                else if (line.contains("No genes left in diploid regions"))
                    message="No genes remained in diploid regions. All genes supplied the baseline. Check coverage and reference choice.";
                else if (line.contains("High SNP contamination detected"))
                    message="The original SNP-contamination check was high. Verify that the allele counts come from one individual.";
                else if (line.contains("NAs in distance matrix"))
                    message="The original fit replaced missing cell distances with zero. Examine low-coverage cells before interpreting clusters.";
                else if (line.contains("cell(s) failed") || line.matches(".*job .+ failed.*"))
                    message="One or more cell or worker calculations failed. Check coverage and compare input and reported cell counts.";
                else if (line.contains("Plotting phylogeny failed"))
                    message="The original phylogeny plot failed. Inspect the saved tree and graphics runtime.";
                else
                    message="Additional upstream warning or error detail was recorded. Inspect the private log for affected observations.";
                counts.merge(message,1,Integer::sum);
            }
        }
        return counts;
    }

    static String checkStatus(Path work) throws IOException {
        Path summary=work.resolve("fit-status.tsv");
        if (!Files.isRegularFile(summary)) throw new IOException("Missing Numbat fit-status.tsv. Inspect caller.log before using any results");
        var rows=Files.readAllLines(summary);
        String header="status\tupstream_outcome\tlast_clone_iteration\tinput_genes\tinput_cells\tphased_observations\tfinal_cells\tfinal_segments\tfinal_cell_segments";
        if (rows.size()!=2 || !rows.get(0).equals(header)) throw new IOException("Incomplete Numbat fit-status.tsv");
        String[] r=rows.get(1).split("\t",-1);
        if (r.length!=9) throw new IOException("Invalid Numbat fit summary");
        int last=Integer.parseInt(r[2]), cells=Integer.parseInt(r[6]), segs=Integer.parseInt(r[7]), joints=Integer.parseInt(r[8]);
        Path original=work.resolve("original");
        if (!Files.isRegularFile(original.resolve("log.txt"))) throw new IOException("Missing original/log.txt");
        if (r[0].equals("no_final_fit") && last>=0 && cells==0 && segs==0 && joints==0 && r[1].startsWith("No ")) return r[0];
        if (!r[0].equals("complete") || !r[1].equals("Success") || last<1 || cells<1 || segs<1 || joints<1)
            throw new IOException("Original Numbat did not produce a complete or documented no-result outcome");
        for (String n:List.of("clone_post_"+last+".tsv","segs_consensus_"+last+".tsv","joint_post_"+last+".tsv",
                "tree_final_"+last+".rds","bulk_clones_final.tsv.gz")) {
            Path p=original.resolve(n);
            if (!Files.isRegularFile(p) || Files.size(p)==0) throw new IOException("Missing original scientific product "+n);
        }
        return r[0];
    }

    private static int execute(ProcessBuilder pb,int timeout) throws Exception {
        Process child;
        try { child=pb.start(); } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Cannot launch Rscript. Install R with Numbat 1.4.2 and select it using --rscript");
        }
        try {
            if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Numbat exceeded --timeout-seconds. Review resources or increase the limit");
            return child.exitValue();
        } finally {
            if (child.isAlive()) {
                var children=OwnedProcesses.descendants(child).toList();
                children.forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().waitFor();
                for (var p:children) if (p.isAlive()) p.onExit().get(10,TimeUnit.SECONDS);
            }
        }
    }
}
