/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.PrsCsxInputs.check;

/** Run pinned original cross-population shrinkage fits and export audited target-allele weights. */
public final class PrsCsxCli {
    private PrsCsxCli() {}
    private static final String ACTION="Install with Python 3.12 tools/literature/install_prscsx.py --home NEW_RUNTIME, then set --home. Use matching reference files, verify the GWAS manifest, and request a new output directory.";
    private static final String HELP="""
        prscsx fit --home RUNTIME --profile v1.1.0|2024-11 --ref PANEL_DIR --bim TARGET.bim
          --manifest GWAS.tsv --chrom all|1,2,... --phi auto|study-grid|POSITIVE_NUMBER --out NEW_DIRECTORY
          [--seed INTEGER] [--iterations N --burnin N] [--thin 5] [--threads 1] [--timeout-minutes 1440]
        The manifest header is pop<TAB>n_gwas<TAB>sumstats. Relative paths resolve beside it.
        Each population is a distinct AFR, AMR, EAS, EUR or SAS discovery GWAS. Supply SNP A1 A2 BETA|OR P|SE.
        Choose one reference type per directory (1kg or ukbb). The study grid fits 1e-6, 1e-4, 1e-2 and 1.
        Each fit produces per-ancestry weights for genotype-score. Only exit 0 admits results.
        Exit 3 indicates a skipped runtime. Exit 2 indicates invalid input, failed fitting or failed verification.
        prscsx combine --train TRAIN.tsv --apply VALIDATION.tsv --scale-from REFERENCE.tsv --out NEW_DIRECTORY
        Use --coefficients COLUMN_WEIGHTS.tsv in place of --train to apply supplied combination weights.
        Tables have sample, then phenotype (train only), then columns named model/pop, e.g. phi01/EUR.
        Fits and evaluates study-grid linear combinations using independent validation IDs and supplied scaling data.
        """;

    private record Runtime(Path python,Path code,Map<?,?> profile) {}
    private static final class MissingRuntime extends IOException {
        private static final long serialVersionUID = 1L;

        MissingRuntime(String message) {
            super(message);
        }
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if(Arrays.equals(args,new String[]{"--help"})) {out.print(HELP);return 0;}
        try {
            if(args.length==0)throw new IOException("Choose fit or combine");
            if(args[0].equals("combine"))return PrsCsxCombine.run(Arrays.copyOfRange(args,1,args.length),out,err);
            if(!args[0].equals("fit"))throw new IOException("Unknown method "+args[0]);
            Map<String,String> o=options(Arrays.copyOfRange(args,1,args.length),Set.of("home","profile","ref","bim","manifest","chrom","phi","out","seed","iterations","burnin","thin","threads","timeout-minutes"));
            int[] status={0};
            externalTransaction(o,"prscsx-fit",(dir,m)->{
                try {
                    fit(o,dir,m,err);
                    m.put("results_admitted",true);
                } catch(Exception ex) {
                    status[0]=ex instanceof MissingRuntime?3:2;
                    m.put("results_admitted",false);
                    String message=(status[0]==3?"SKIPPED: ":"ERROR: ")+ex.getMessage()+"\n"+ACTION;
                    Files.writeString(dir.resolve("WARNINGS.md"),message+"\n");
                    err.println(message);
                }
            });
            if(status[0]==0)out.println("Completed PRS-CSx fit: "+o.get("out"));
            return status[0];
        } catch(Exception failure) {
            err.println("ERROR: "+failure.getMessage()+"\nSee prscsx --help.");
            return 2;
        }
    }

    private static void fit(Map<String,String> o,Path dir,Map<String,Object> manifest,PrintStream err)throws Exception {
        Path ref=path(o,"ref"),bim=path(o,"bim");
        String name=bim.getFileName().toString();
        check(name.endsWith(".bim")&&name.length()>4,"Target must end in .bim");
        Set<Integer> chromosomes=new LinkedHashSet<>();
        String requested=required(o,"chrom");
        if(requested.equals("all"))for(int i=1;i<=22;i++)chromosomes.add(i);
        else for(String s:requested.split(",",-1)) {
            int chr=Integer.parseInt(s);check(chr>=1&&chr<=22&&chromosomes.add(chr),"Invalid or repeated autosome "+s);
        }
        String phi=required(o,"phi");
        List<String> settings=phi.equals("study-grid")?List.of("1e-6","1e-4","1e-2","1"):List.of(phi);
        for(String v:settings)if(!v.equals("auto"))check(Double.isFinite(Double.parseDouble(v))&&Double.parseDouble(v)>0,"Phi must be finite and positive");
        Path work=Files.createDirectory(dir.resolve("work"));
        String profile=required(o,"profile");
        int threads=integer(o,"threads",1,1,1024),minutes=integer(o,"timeout-minutes",1440,1,10080);
        Runtime runtime=runtime(path(o,"home"),profile,work,threads);
        manifest.put("upstream_revision",runtime.profile.get("revision"));
        PrsCsxInputs inputs=new PrsCsxInputs(path(o,"manifest"),bim,ref,chromosomes);
        manifest.put("panel",inputs.panel);
        manifest.put("populations",inputs.studies.stream().map(PrsCsxInputs.Study::pop).toList());
        manifest.put("expected_model_rows",inputs.expectedCounts);
        Map<String,String> provenance=new LinkedHashMap<>();
        inputs.hashes.forEach((p,h)->provenance.put(p.toString(),h));
        manifest.put("input_sha256",provenance);
        int pops=inputs.studies.size();
        check(o.containsKey("iterations")==o.containsKey("burnin"),"Set --iterations and --burnin together");
        int iterations=integer(o,"iterations",1000*pops,2,Integer.MAX_VALUE);
        int burn=integer(o,"burnin",500*pops,0,iterations-1);
        int thin=integer(o,"thin",5,1,iterations-burn);
        int retained=(iterations-burn)/thin;
        check(retained>0 && iterations/thin-burn/thin==retained,"Upstream's normalization and retained-draw counts would differ. Adjust iterations, burnin or thin.");
        manifest.put("retained_draws_per_chain",retained);
        if(o.containsKey("seed")) { long seed=Long.parseLong(o.get("seed"));check(seed>=0&&seed<=4294967295L,"Seed outside NumPy uint32 range"); }
        Path export=Files.createDirectory(work.resolve("pending-weights"));
        List<String> warnings=new ArrayList<>();
        if(!o.containsKey("seed"))warnings.add("No seed supplied. Independent posterior draws can differ.");
        if(inputs.positionDifferences>0)warnings.add(inputs.positionDifferences+" target positions differ from reference positions. The original sampler harmonizes identifiers and alleles. Check genome builds before coordinate-based follow-up.");
        for(String value:settings) {
            String label=value.equals("auto")?"auto":"phi-"+Double.toString(Double.parseDouble(value));
            Path raw=Files.createDirectory(work.resolve(label));
            List<String> args=new ArrayList<>(List.of("--ref_dir="+ref,"--bim_prefix="+bim.resolveSibling(name.substring(0,name.length()-4)),
                "--sst_file="+String.join(",",inputs.studies.stream().map(s->s.file().toString()).toList()),
                "--n_gwas="+String.join(",",inputs.studies.stream().map(s->Integer.toString(s.n())).toList()),
                "--pop="+String.join(",",inputs.studies.stream().map(PrsCsxInputs.Study::pop).toList()),
                "--chrom="+String.join(",",chromosomes.stream().map(String::valueOf).toList()),"--out_dir="+raw,"--out_name=result",
                "--n_iter="+iterations,"--n_burnin="+burn,"--thin="+thin));
            if(!value.equals("auto"))args.add("--phi="+value);
            if(o.containsKey("seed"))args.add("--seed="+o.get("seed"));
            List<String> command=new ArrayList<>(List.of(runtime.python.toString(),"-I","-B","-c",
                "import sys,runpy; p=sys.argv.pop(1); sys.path.insert(0,p); runpy.run_path(p+'/PRScsx.py',run_name='__main__')",runtime.code.toString()));
            command.addAll(args);
            int code=process(command,raw,threads,minutes);
            check(code==0,"Original sampler exited "+code+". See work/"+label+"/stderr.log.");
            try(var lines=Files.lines(raw.resolve("stderr.log"))) {
                check(lines.noneMatch(line->line.contains("RuntimeWarning:")),"Numerical warning in original fit. Inspect work/"+label+"/stderr.log.");
            }
            for(int i=0;i<pops;i++)exportWeights(inputs,i,raw,export.resolve(label+"-"+inputs.studies.get(i).pop()+".tsv"));
        }
        inputs.recheck();
        verifySource(runtime.code,runtime.profile);
        Files.writeString(dir.resolve("WARNINGS.md"),warnings.isEmpty()?"No fit warnings.\n":String.join("\n",warnings)+"\n");
        Files.move(export,dir.resolve("weights"));
        manifest.put("warnings",warnings);
        for(String warning:warnings)err.println("WARNING: "+warning);
    }

    private static void exportWeights(PrsCsxInputs inputs,int index,Path raw,Path out)throws IOException {
        String pop=inputs.studies.get(index).pop();
        try(var writer=Files.newBufferedWriter(out)) {
            writer.write("variant\tea\toa\tweight\n");
            for(int chr:inputs.chromosomes) {
                List<Path> files;
                try(var names=Files.list(raw)) {
                    files=names.filter(p->p.getFileName().toString().startsWith("result_"+pop+"_pst_eff_")&&p.getFileName().toString().endsWith("_chr"+chr+".txt")).toList();
                }
                check(files.size()==1,"Missing or ambiguous posterior output for "+pop+"/"+chr);
                Set<String> seen=new HashSet<>();
                try(var in=Files.newBufferedReader(files.get(0))) {
                    for(String line;(line=in.readLine())!=null;) {
                        String[] f=PrsCsxInputs.fields(line);
                        check(f.length==6,"Invalid posterior effect row for "+pop);
                        var v=inputs.variants.get(f[1]);
                        check(v!=null && (v.expected&(1<<index))!=0 && seen.add(f[1]) && v.chr==chr && Integer.parseInt(f[0])==chr
                            && v.referencePosition==Integer.parseInt(f[2]) && v.pair(f[3],f[4]) && Double.isFinite(Double.parseDouble(f[5])),
                            "Unexpected posterior variant, coordinate, allele or effect: "+f[1]);
                        FollowupSupport.row(writer,new String[]{f[1],f[3],f[4],f[5]});
                    }
                }
                check(seen.size()==inputs.expectedCounts.get(pop+"/"+chr),"Posterior SNP set incomplete for "+pop+"/"+chr);
            }
        }
    }

    private static Path path(Map<String,String> o,String key){return Path.of(required(o,key)).toAbsolutePath().normalize();}

    private static Runtime runtime(Path home,String profile,Path work,int threads)throws Exception {
        Map<?,?> lock;
        try(var stream=PrsCsxCli.class.getResourceAsStream("/org/jlinalg/omics/prscsx-runtime.json")) {
            if(stream==null)throw new IOException("Packaged PRS-CSx runtime profile missing");
            lock=(Map<?,?>)SimpleJson.parse(new String(stream.readAllBytes(),StandardCharsets.UTF_8));
        }
        Map<?,?> selected=(Map<?,?>)((Map<?,?>)lock.get("profiles")).get(profile);
        check(selected!=null,"Unknown profile "+profile);
        Path source=home.resolve(profile);
        Path python=home.resolve(System.getProperty("os.name").startsWith("Windows")?"env/Scripts/python.exe":"env/bin/python");
        if(!Files.isExecutable(python))throw new MissingRuntime("Python runtime unavailable at "+python);
        verifySource(source,selected);
        String probe="import sys,numpy,scipy,h5py; print('%d.%d'%sys.version_info[:2],numpy.__version__,scipy.__version__,h5py.__version__)";
        Map<?,?> packages=(Map<?,?>)lock.get("packages");
        String expected=lock.get("python")+" "+packages.get("numpy")+" "+packages.get("scipy")+" "+packages.get("h5py");
        if(process(List.of(python.toString(),"-I","-B","-c",probe),work,threads,2)!=0 ||
                !Files.readString(work.resolve("stdout.log")).trim().equals(expected))
            throw new MissingRuntime("Python dependencies differ from the pinned runtime. See work/stderr.log.");
        return new Runtime(python,source,selected);
    }

    private static void verifySource(Path source,Map<?,?> profile)throws IOException {
        for(var f:((Map<?,?>)profile.get("files")).entrySet()) {
            Path p=source.resolve((String)f.getKey());
            if(!Files.isRegularFile(p)||!FollowupSupport.hash(p).equals(f.getValue()))throw new MissingRuntime("Missing or changed original PRS-CSx file: "+p);
        }
    }

    private static int process(List<String> command,Path dir,int threads,int minutes)throws IOException,InterruptedException {
        var builder=new ProcessBuilder(command).directory(dir.toFile()).redirectOutput(dir.resolve("stdout.log").toFile()).redirectError(dir.resolve("stderr.log").toFile());
        for(String k:List.of("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMEXPR_NUM_THREADS"))builder.environment().put(k,String.valueOf(threads));
        Process p=builder.start();
        try {
            if(!p.waitFor(minutes,TimeUnit.MINUTES))throw new IOException("PRS-CSx timed out. Increase --timeout-minutes or reduce the chromosome selection.");
            return p.exitValue();
        } finally {
            if(p.isAlive()){p.destroyForcibly();p.waitFor();}
        }
    }
}
