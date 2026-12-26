/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;

final class IntogenOriginal {
    static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String reason) { super(reason); }
    }
    private final Map<String,String> opts;
    private final Map<String,Object> manifest;
    private final Path stage, work, products, source;
    private final Map<String,String> env=new HashMap<>();
    private final List<String> warnings=new ArrayList<>();

    IntogenOriginal(Map<String,String> opts, Map<String,Object> manifest, Path stage, Path work, Path products) {
        this.opts=opts;this.manifest=manifest;this.stage=stage;this.work=work;this.products=products;
        source=work.resolve("v2023");
    }

    Map<String,Object> run(String operation) throws Exception {
        IntogenSource.unpack(source);
        manifest.put("upstream_commit",IntogenSource.COMMIT);
        manifest.put("source_archive_sha256",IntogenSource.HASH);
        if (operation.equals("export-source")) {
            Files.move(source,products.resolve("v2023"));
            return Map.of("release","v2023","warnings",warnings);
        }
        if (operation.equals("ballots-original")) {
            env.put("INTOGEN_DATASETS",work.toString()); // Parser uses only the seven input tables.
            ballots();
            return Map.of("operation",operation,"release","v2023","warnings",warnings);
        }
        Path data=directory("datasets");
        env.put("INTOGEN_DATASETS",data.toString());
        if (operation.equals("combine-original")) combination(data);
        else if (operation.equals("dndscv-original")) dndscv(data);
        else pipeline(data);
        return Map.of("operation",operation,"release","v2023","warnings",warnings);
    }

    private Path directory(String option) throws IOException {
        Path path=Path.of(FollowupSupport.required(opts,option)).toAbsolutePath().normalize();
        if (!Files.isDirectory(path)) throw new NoSuchFileException("--"+option+" directory "+path);
        return path;
    }

    void refine(Set<String> census) throws Exception {
        // The release reads both reference sets at import. Only pan-cancer membership
        // participates in this stage. Do not require or infer tumour-specific negatives.
        long seed=Long.parseLong(opts.getOrDefault("rng-seed","1"));
        if (seed<0 || seed>4294967295L) throw new IOException("--rng-seed must be in 0..4294967295");
        Path python=IntogenCli.file(opts,"refine-python");
        IntogenSource.unpack(source);
        IntogenSource.prepareCombination(source,work);
        try (var writer=Files.newBufferedWriter(Files.createDirectory(work.resolve("cgc")).resolve("cancer_gene_census_parsed.tsv"))) {
            writer.write("Gene Symbol\tcancer_type\n");
            for (String symbol:new TreeSet<>(census)) FollowupSupport.row(writer,new String[]{symbol,""});
        }
        Files.createFile(Files.createDirectory(work.resolve("others")).resolve("negative_gene_set.tsv"));
        env.put("PYTHONHASHSEED",Long.toString(seed));
        env.put("INTOGEN_DATASETS",work.toString());
        env.put("PYTHONDONTWRITEBYTECODE","1");
        manifest.put("source_archive_sha256",IntogenSource.HASH);
        manifest.put("python_sha256",FollowupSupport.hash(python));
        invoke(List.of(python.toString(),work.resolve("combine_driver.py").toString(),"refine",
                source.toString(),work.resolve("module-hashes.json").toString(),
                products.resolve("refinement.json").toString(),Long.toString(seed),products.toString()),"refine");
        var fitted=IntogenTables.weights(products.resolve("weights.tsv"));
        for (double w:fitted) if (!Double.isFinite(w)) throw new IOException("Nonfinite refined method weight");
    }

    private void combination(Path data) throws Exception {
        IntogenSource.prepareCombination(source,work);
        for (String relative : List.of("cgc/cancer_gene_census_parsed.tsv","others/negative_gene_set.tsv")) {
            Path f=data.resolve(relative);
            if (!Files.isRegularFile(f)) throw new Unavailable("Restore the IntOGen v2023 combination reference "+f);
            manifest.put(relative, FollowupSupport.hash(f));
        }
        String seed=opts.getOrDefault("rng-seed","-");
        if (!seed.equals("-")) {
            long value=Long.parseLong(seed);
            if (value<0 || value>4294967295L) throw new IOException("--rng-seed must be in 0..4294967295");
            env.put("PYTHONHASHSEED",seed);
        } else warnings.add("The original combination uses stochastic optimization and imputation. Use --rng-seed and retain runtime versions for repeatable numerical comparisons.");
        var cmd=new ArrayList<>(List.of(FollowupSupport.executable(opts.getOrDefault("python","python3")),
                work.resolve("combine_driver.py").toString(),"combine",source.toString(),work.resolve("module-hashes.json").toString(),
                stage.resolve("combination-runtime.json").toString(),seed,"-o",products.resolve("cohort").toString()));
        for (String method : List.of("oncodrivefml","oncodriveclustl","dndscv","smregions","cbase","mutpanning","hotmaps"))
            cmd.addAll(List.of("--"+method,IntogenCli.file(opts,method).toString()));
        invoke(cmd,"combination");
        // step1 and step3b are source-produced Python pickles. Validate gzip integrity without deserialization.
        for (String suffix : List.of("step1","step1b","step2","step3","step3b","stouffer.out.gz","01.out.gz","05.out.gz")) {
            Path f=products.resolve("cohort."+suffix);
            if (!Files.isRegularFile(f)) throw new IOException("Original combination omitted "+f.getFileName());
            try (var stream=new GZIPInputStream(Files.newInputStream(f))) {
                if (stream.transferTo(OutputStream.nullOutputStream())==0) throw new IOException("Empty original gzip product "+f.getFileName());
            }
        }
        for (String cutoff : List.of("01","05")) {
            try (var table=IntogenTables.open(products.resolve("cohort."+cutoff+".out.gz"),List.of("SYMBOL","TIER","RANKING"))) {
                long n=table.stream().count();
                manifest.put("driver_rows_"+cutoff,n);
                if (n==0) warnings.add("The original "+cutoff+" tier table contains zero candidates.");
            }
        }
    }

    private void ballots() throws Exception {
        IntogenSource.prepareCombination(source,work);
        int top=FollowupSupport.integer(opts,"top",40,1,Integer.MAX_VALUE);
        var cmd=new ArrayList<>(List.of(FollowupSupport.executable(opts.getOrDefault("python","python3")),
                work.resolve("combine_driver.py").toString(),"ballots",source.toString(),work.resolve("module-hashes.json").toString(),
                stage.resolve("ballot-runtime.json").toString(),"-",products.toString(),Integer.toString(top)));
        for (String m:List.of("oncodrivefml","oncodriveclustl","dndscv","smregions","cbase","mutpanning","hotmaps"))
            cmd.addAll(List.of(m,IntogenCli.file(opts,m).toString()));
        invoke(cmd,"ballots");
        for (String output:List.of("ballots.tsv","pvalues.tsv")) if (!Files.isRegularFile(products.resolve(output))) throw new IOException("Original ballot parser omitted "+output);
        try (var table=IntogenTables.open(products.resolve("ballots.tsv"),List.of("METHOD","SYMBOL","RANK"))) {
            long n=table.stream().count();
            manifest.put("source_method_ballots",n);
            if (n==0) warnings.add("The original parser nominated no candidates. Inspect the seven method Q-value columns.");
        }
        if (top!=40) warnings.add("Requested ballot depth "+top+" differs from the released v2023 main program default of 40.");
    }

    private void dndscv(Path data) throws Exception {
        Path ref=data.resolve("dndscv/RefCDS.rda");
        if (!Files.isRegularFile(ref)) throw new Unavailable("Supply the assembly-matched dNdScv reference "+ref);
        manifest.put("dndscv_reference_sha256",FollowupSupport.hash(ref));
        if (opts.containsKey("r-library")) env.put("R_LIBS_USER",directory("r-library").toString());
        String r=FollowupSupport.executable(opts.getOrDefault("rscript","Rscript"));
        String probe="if (!requireNamespace('dndscv',quietly=TRUE)) {message('SKIP3. Install dndscv 0.0.1.0.');quit(status=3)};"
                +"cat(as.character(packageVersion('dndscv')))";
        invoke(List.of(r,"--vanilla","-e",probe),"dndscv-version");
        String version=Files.readString(stage.resolve("dndscv-version.stdout")).strip();
        if (!version.equals("0.0.1.0")) throw new Unavailable("Install the validated original dndscv 0.0.1.0 in --r-library. Found "+version);
        Path input=IntogenCli.file(opts,"mutations");
        var canonical=List.of("sampleID","chr","pos","ref","mut");
        var normalized=List.of("SAMPLE","CHROMOSOME","POSITION","REF","ALT");
        Path formatted=work.resolve("dndscv.in.tsv.gz");
        try (var table=IntogenTables.open(input,List.of());
             var out=new BufferedWriter(new OutputStreamWriter(new java.util.zip.GZIPOutputStream(Files.newOutputStream(formatted)),StandardCharsets.UTF_8))) {
            var header=table.getHeaderMap().keySet();
            var names=header.containsAll(canonical)?canonical:normalized;
            if (!header.containsAll(names)) throw new IOException("Expected dNdScv sampleID/chr/pos/ref/mut or IntOGen SAMPLE/CHROMOSOME/POSITION/REF/ALT columns");
            FollowupSupport.row(out,canonical.toArray(String[]::new));
            long rows=0;
            for (var row:table) {FollowupSupport.row(out,names.stream().map(row::get).toArray(String[]::new));rows++;}
            manifest.put("mutation_input_rows",rows);
        }
        var outputs=List.of("cohort.dndscv.tsv.gz","cohort.dndscv_annotmuts.tsv.gz","cohort.dndscv_genemuts.tsv.gz");
        var cmd=new ArrayList<>(List.of(r,"--vanilla",source.resolve("build/containers/dndscv/dndscv.R").toString(),formatted.toString()));
        for (var name:outputs) cmd.add(products.resolve(name).toString());
        invoke(cmd,"dndscv");
        for (String output:outputs) if (!Files.isRegularFile(products.resolve(output))) throw new IOException("Original dNdScv omitted "+output);
        long genes;
        try (var table=IntogenTables.open(products.resolve(outputs.get(0)),List.of("gene_name","pallsubs_cv","qallsubs_cv"))) {
            genes=table.stream().count();
        }
        if (genes==0) throw new IOException("Original dNdScv returned only headers and supplied no selection estimates. Inspect dndscv.stderr and the mutation and reference assemblies");
        manifest.put("selection_gene_rows",genes);
        for (String name:outputs.subList(1,3)) {
            try (var table=IntogenTables.open(products.resolve(name),List.of())) {
                manifest.put(name+"_rows",table.stream().count());
            }
        }
        String messages=Files.readString(stage.resolve("dndscv.stderr"));
        if (messages.toLowerCase(Locale.ROOT).contains("warning"))
            warnings.add("Original dNdScv issued a warning. Inspect dndscv.stderr for shared-variant, sample and model diagnostics before interpreting selection.");
        if (!FollowupSupport.hash(ref).equals(manifest.get("dndscv_reference_sha256"))) throw new IOException("The dNdScv reference changed during execution");
    }

    private void pipeline(Path data) throws Exception {
        Path input=Path.of(FollowupSupport.required(opts,"input")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input) && !Files.isDirectory(input)) throw new NoSuchFileException("--input "+input);
        if (input.toString().chars().anyMatch(Character::isWhitespace))
            throw new IOException("The released Nextflow graph tokenizes the input path at whitespace. Provide a whitespace-free input path");
        Path images=directory("containers");
        var missing=new ArrayList<String>();
        for (String image:List.of("intogen-core","signature","oncodrivefml","oncodriveclustl","vep","dndscv","smregions",
                "cbase","mutpanning","hotmaps","deconstructsigs","intogen-combination"))
            if (!Files.isRegularFile(images.resolve(image+".simg"))) missing.add(image+".simg");
        if (!missing.isEmpty()) throw new Unavailable("Restore the original v2023 Singularity images under "+images+": "+String.join(", ",missing));
        if (opts.containsKey("singularity")) {
            Path bin=IntogenCli.file(opts,"singularity");
            Path tools=Files.createDirectory(work.resolve("bin"));
            Files.createSymbolicLink(tools.resolve("singularity"),bin);
            env.put("PATH",tools+File.pathSeparator+System.getenv("PATH"));
        }
        String profile=opts.getOrDefault("profile","local");
        if (!Set.of("local","bbglab").contains(profile)) throw new IOException("Available original profiles are local and bbglab");
        Path annotations=opts.containsKey("annotations") ? IntogenCli.file(opts,"annotations") : source.resolve("config/annotations.txt");
        Path results=products.resolve("results");
        var cmd=new ArrayList<>(List.of(FollowupSupport.executable(opts.getOrDefault("nextflow","nextflow")),
                "run",source.resolve("intogen.nf").toString(),"-profile",profile,"-with-trace",stage.resolve("nextflow-trace.tsv").toString(),
                "--input",input.toString(),"--output",results.toString(),"--stepsFolder",results.resolve("steps").toString(),
                "--containers",images.toString(),"--datasets",data.toString(),"--annotations",annotations.toString()));
        if (opts.containsKey("seed")) cmd.addAll(List.of("--seed",Integer.toString(Integer.parseInt(opts.get("seed")))));
        env.put("NXF_DEFAULT_DSL","1");
        env.put("SINGULARITY_BINDPATH",appendBinds(System.getenv("SINGULARITY_BINDPATH"),data,images,input,work,products,annotations.getParent()));
        try { invoke(cmd,"pipeline"); }
        finally {
            Path log=work.resolve(".nextflow.log");
            if (Files.isRegularFile(log)) Files.copy(log,stage.resolve("nextflow.log"));
        }
        int jobs=0;
        if (!Files.isRegularFile(stage.resolve("nextflow-trace.tsv"))) throw new IOException("Nextflow exited without writing the requested task trace. Check nextflow.log and pipeline.stderr");
        try (var trace=IntogenTables.open(stage.resolve("nextflow-trace.tsv"),List.of("process","status","exit"))) {
            for (var row:trace) {
                if (!Set.of("CACHED","COMPLETED").contains(row.get("status")) || !row.get("exit").equals("0"))
                    throw new IOException("Nextflow process "+row.get("process")+" has status "+row.get("status")+" and exit "+row.get("exit")+". Inspect nextflow-trace.tsv and nextflow.log");
                jobs++;
            }
        }
        if (jobs==0) throw new IOException("Nextflow completed without a task trace");
        for (String name : List.of("cohorts.tsv","mutations.tsv","drivers.tsv","unique_drivers.tsv","unfiltered_drivers.tsv"))
            if (!Files.isRegularFile(results.resolve(name)) || Files.size(results.resolve(name))==0)
                throw new IOException("Workflow did not publish "+name);
        try (var cohorts=IntogenTables.open(results.resolve("cohorts.tsv"),List.of("COHORT","CANCER_TYPE","PLATFORM","MUTATIONS","SAMPLES"))) {
            if (!cohorts.iterator().hasNext()) throw new IOException("The original workflow produced an empty cohort summary. Check OpenVariant metadata and input paths");
        }
        manifest.put("successful_nextflow_tasks",jobs);
    }

    private static String appendBinds(String existing, Path... paths) {
        var dirs=new LinkedHashSet<String>();
        if (existing!=null && !existing.isBlank()) dirs.add(existing);
        for (Path p:paths) dirs.add((Files.isDirectory(p)?p:p.getParent()).toString());
        return String.join(",",dirs);
    }

    private static String tail(Path file) throws IOException {
        try (var in=new RandomAccessFile(file.toFile(),"r")) {
            byte[] b=new byte[(int)Math.min(48*1024,in.length())];
            in.seek(in.length()-b.length);in.readFully(b);return new String(b,StandardCharsets.UTF_8);
        }
    }

    private void invoke(List<String> cmd,String label) throws Exception {
        Path stdout=stage.resolve(label+".stdout"),stderr=stage.resolve(label+".stderr");
        var builder=new ProcessBuilder(cmd).directory(work.toFile()).redirectOutput(stdout.toFile()).redirectError(stderr.toFile());
        builder.environment().putAll(env);
        manifest.put("command",cmd);
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",0,0,Integer.MAX_VALUE);
        Process child;
        try { child=builder.start(); }
        catch(IOException e) { throw new Unavailable("Cannot start "+cmd.get(0)+". Install the required runtime or supply its executable path"); }
        try {
            child.getOutputStream().close();
            if (timeout!=0 && !child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original "+label+" exceeded --timeout-seconds; inspect its logs");
            int exit=child.waitFor();
            manifest.put("upstream_exit",exit);
            if (exit!=0) {
                String explanation=tail(stderr)+"\n"+tail(stdout);
                String lower=explanation.toLowerCase(Locale.ROOT);
                if (explanation.contains("SKIP3.") || lower.contains("singularity: command not found")
                        || lower.contains("cannot find singularity") || lower.contains("dsl1 is no longer supported")
                        || lower.contains("cannot find java") || lower.contains("singularity: not found"))
                    throw new Unavailable("Original "+label+" requires a compatible installed runtime or reference. See "+label+".stderr and "+label+".stdout");
                throw new IOException("Original "+label+" exited "+exit+". Inspect "+label+".stderr and "+label+".stdout");
            }
        } finally {
            if (child.isAlive()) {
                var children=OwnedProcesses.descendants(child).toList();
                child.destroy();
                if (!child.waitFor(8,TimeUnit.SECONDS)) child.destroyForcibly().onExit().join();
                for (var handle:children) if (handle.isAlive()) handle.destroyForcibly();
            }
        }
    }
}
