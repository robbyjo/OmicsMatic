/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Runs the original HuMingLab scripts against private staged inputs and validates all declared products. */
final class MapsOriginal {
    private static final String REVISION = "0dfac91b74f465f49b130ef3007de1857d62ba66";
    private static final Map<String,String> SCRIPTS = Map.of(
            "MAPS.py","566d5347caa453b8b745eb847eb972a6467a96ffcc5c13bd9c892a4d85f92ec1",
            "make_maps_runfile.py","6fa3206042032fe4a9194acb6b11c8cc2a636dedf494fdca34f7cf8b22e7cd49",
            "MAPS_regression_and_peak_caller.r","85e66cc34fc4e06891495c8bb60cbaaad4ecb6e2fbf3cc2caa72ef99e68578c6",
            "MAPS_peak_formatting.r","15e582f09133f1c9edd86b0252bbb908aeeffc2392799cc91b8b13c111998ac1");

    static final class Missing extends IOException {
        private static final long serialVersionUID = 1L;
        Missing(String reason) { super(reason); }
    }

    private final Path stage, work, products;
    private final String exe;
    private final int timeout;
    private final Map<String,Object> receipt;
    private final List<List<String>> commands = new ArrayList<>();
    private final List<String> warnings = new ArrayList<>();

    private MapsOriginal(Map<String,String> opts, Path stage, Path scratch, Path products,
                         Map<String,Object> receipt, boolean python) {
        this.stage=stage; this.work=scratch; this.products=products; this.receipt=receipt;
        String key=python?"python":"rscript";
        exe=FollowupSupport.executable(opts.getOrDefault(key,
                System.getenv().getOrDefault(python?"MAPS_PYTHON":"MAPS_RSCRIPT",python?"python":"Rscript")));
        timeout=opts.containsKey("timeout-seconds")?MapsInputs.positive(opts,"timeout-seconds"):0;
        receipt.put("upstream_source_commit",REVISION);
        receipt.put("upstream_commands",commands);
    }

    static Map<String,Object> run(String operation, Map<String,String> opts, Path stage, Path scratch,
                                  Path products, Map<String,Object> receipt) throws Exception {
        boolean python=operation.equals("prepare-original");
        var runner=new MapsOriginal(opts,stage,scratch,products,receipt,python);
        runner.probe(python,operation.equals("fit-call-original"));
        if (python) runner.prepare(MapsInputs.preparation(opts));
        else if (operation.equals("fit-call-original")) runner.fit(opts);
        else runner.format(MapsInputs.path(opts,"peaks"),MapsInputs.positive(opts,"bin-size"));
        return Map.of("warnings",runner.warnings);
    }

    private void probe(boolean python, boolean fit) throws Exception {
        List<String> args;
        String dependencies;
        if (python) {
            dependencies="Python with pandas and NumPy";
            args=List.of("-c","import sys, pandas, numpy; print(sys.version); print('pandas',pandas.__version__,'numpy',numpy.__version__)");
        } else {
            dependencies=fit?"R with VGAM, MASS and data.table":"R with data.table";
            String packages=fit?"c('VGAM','MASS','data.table')":"'data.table'";
            args=List.of("--vanilla","-e","cat(R.version.string,'\\n'); for (p in "+packages+
                    ") { if (!requireNamespace(p,quietly=TRUE)) stop(paste('Missing',p)); cat(p,as.character(packageVersion(p)),'\\n') }");
        }
        int rc=invoke("runtime",args,timeout>0?timeout:60);
        if (rc!=0) throw new Missing("Install "+dependencies+" and select it with "+(python?"--python":"--rscript")+
                ". "+tail(stage.resolve("runtime.stderr")));
        receipt.put("upstream_runtime",Files.readString(stage.resolve("runtime.stdout")).strip());
    }

    private int invoke(String label, List<String> args, int seconds) throws Exception {
        List<String> cmd=new ArrayList<>(List.of(exe)); cmd.addAll(args); commands.add(List.copyOf(cmd));
        var pb=new ProcessBuilder(cmd).directory(work.toFile()).redirectOutput(stage.resolve(label+".stdout").toFile())
                .redirectError(stage.resolve(label+".stderr").toFile());
        pb.environment().put("PYTHONDONTWRITEBYTECODE","1");
        Process child;
        try { child=pb.start(); }
        catch (IOException e) { throw new Missing("Cannot start "+exe+". Specify the installed runtime explicitly. "+e.getMessage()); }
        try {
            child.getOutputStream().close();
            if (seconds>0 && !child.waitFor(seconds,TimeUnit.SECONDS)) throw new IOException(label+" exceeded --timeout-seconds. See "+label+".stderr.");
            return child.waitFor();
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().onExit().join();
            }
        }
    }

    private static String tail(Path file) throws IOException {
        try (var in=new RandomAccessFile(file.toFile(),"r")) {
            byte[] data=new byte[(int)Math.min(2048,in.length())];
            in.seek(in.length()-data.length); in.readFully(data);
            return new String(data,StandardCharsets.UTF_8).strip();
        }
    }

    private void script(String label, String name, List<String> args) throws Exception {
        Path source=work.resolve(name);
        if (!Files.exists(source)) {
            try (var in=MapsOriginal.class.getResourceAsStream("/org/jlinalg/omics/maps/"+name)) {
                if (in==null) throw new IOException("Packaged original script is missing: "+name);
                Files.copy(in,source);
            }
            if (!SCRIPTS.get(name).equals(FollowupSupport.hash(source))) throw new IOException("Packaged script checksum differs: "+name);
        }
        var cmd=new ArrayList<String>();
        if (name.endsWith(".r")) cmd.add("--vanilla");
        cmd.add(name); cmd.addAll(args);
        int rc=invoke(label,cmd,timeout);
        if (rc!=0) throw new IOException("Original "+name+" exited "+rc+". See "+label+".stderr. "+tail(stage.resolve(label+".stderr")));
        try (var lines=Files.lines(stage.resolve(label+".stderr"))) {
            if (lines.anyMatch(line -> line.contains("Warning") || line.contains("RuntimeWarning")))
                warnings.add("Original "+name+" reported a warning. Inspect "+label+".stderr before interpreting the result.");
        }
    }

    private static void stageInput(Path source, Path target) throws IOException {
        // Original operations read these files. Keeping each one in a separate work directory
        // protects the user's directory from the caller's neighboring output filenames.
        // A relative symlink is interpreted from its parent. Linking the symlink itself into a new directory breaks that reference.
        Path data=source.toRealPath();
        try { Files.createLink(target,data); }
        catch (IOException | UnsupportedOperationException noLink) { Files.copy(data,target); }
    }

    private void promote(String name, String output) throws IOException {
        Path file=work.resolve(name);
        if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("Original MAPS did not produce "+name+". Inspect its stdout and stderr.");
        Files.move(file,products.resolve(output));
    }

    private void prepare(MapsInputs.Preparation p) throws Exception {
        // A simple internal basename also accommodates user inputs with pandas runfile delimiters.
        stageInput(p.peaks(),work.resolve("anchors.bed"));
        stageInput(p.features(),work.resolve("features.tsv"));
        String stem="mapsrun";
        for (String chr:p.chromosomes()) {
            stageInput(p.longFile(chr),work.resolve(stem+"."+chr+".long.intra.bedpe"));
            stageInput(p.shortFile(chr),work.resolve(stem+"."+chr+".shrt.vip.bed"));
        }
        script("configuration","make_maps_runfile.py",List.of(stem,"./","anchors.bed","features.tsv","./","./",
                Integer.toString(p.binSize()),Integer.toString(p.autosomes()),"./",p.sexChroms().equals("none")?"NA":p.sexChroms(),
                "--BINNING_RANGE",Integer.toString(p.range())));
        script("prepare","MAPS.py",List.of("maps_"+stem+".maps"));
        String set=stem+"."+(p.binSize()/1000)+"k";
        for (String chr:p.chromosomes()) {
            String and=MapsInputs.rawName(chr,set,"and"), xor=MapsInputs.rawName(chr,set,"xor");
            if (!Files.exists(work.resolve(and)) && !Files.exists(work.resolve(xor))) {
                warnings.add("MAPS produced no regression tables for "+chr+". Check its short reads, intrachromosomal long reads and anchors before fitting this chromosome.");
            } else {
                promote(and,p.regName(chr,"and")); promote(xor,p.regName(chr,"xor"));
            }
        }
        Path qc=work.resolve(stem+".maps.qc");
        if (!Files.isRegularFile(qc)) throw new IOException("MAPS preprocessing exited without its QC file.");
        Files.move(qc,products.resolve(p.qcName()));
    }

    private void fit(Map<String,String> opts) throws Exception {
        String id=MapsInputs.dataset(opts);
        int bin=MapsInputs.positive(opts,"bin-size"), autosomes=MapsInputs.positive(opts,"autosomes");
        String sex=MapsInputs.sex(opts);
        var chroms=MapsInputs.chromosomes(autosomes,sex);
        String model=opts.getOrDefault("model","pospoisson");
        if (!Set.of("pospoisson","negbinom").contains(model)) throw new IllegalArgumentException("Use --model pospoisson or negbinom.");
        Path dir=MapsInputs.path(opts,"reg-dir");
        for (String chr:chroms) for (String group:List.of("and","xor")) {
            String raw=MapsInputs.rawName(chr,id,group);
            stageInput(dir.resolve(raw),work.resolve(raw));
        }
        String filter="None";
        if (opts.containsKey("filter")) {
            filter="excluded-bins.tsv"; stageInput(MapsInputs.path(opts,"filter"),work.resolve(filter));
            if (opts.containsKey("model")) warnings.add("The original six-argument R caller ignores the supplied filter. Omit --model to apply a filter with its default positive-Poisson model.");
        }
        var args=new ArrayList<>(List.of("./",id,Integer.toString(bin),autosomes+(sex.equals("none")?"":sex),filter));
        if (opts.containsKey("model")) args.add(model);
        try {
            script("fit","MAPS_regression_and_peak_caller.r",args);
        } catch (IOException failure) {
            String hint="";
            if (opts.containsKey("filter") && !opts.containsKey("model") && !sex.equals("none"))
                hint=" The original five-argument caller can fail to read its filter when sex chromosomes are selected. Check fit.stderr and the chromosome selection.";
            if (model.equals("negbinom"))
                hint+=" For a MASS theta estimation error, inspect count variation and convergence for the chromosome and anchor class reported in fit.stdout.";
            if (hint.isEmpty()) throw failure;
            throw new IOException(failure.getMessage()+hint,failure);
        }
        List<String> manifest=new ArrayList<>(List.of("chromosome\tset\tpath"));
        for (String chr:chroms) for (String group:List.of("and","xor")) {
            String name=MapsInputs.rawName(chr,id,group)+".MAPS2_"+model;
            promote(name,name); manifest.add(chr+"\t"+group.toUpperCase(Locale.ROOT)+"\t"+name);
        }
        Files.write(products.resolve("fits.tsv"),manifest,StandardCharsets.UTF_8);
        String peak=id+".2.peaks";
        if (!Files.exists(work.resolve(peak))) {
            try (var log=Files.lines(stage.resolve("fit.stdout"))) {
                if (log.anyMatch(line -> line.contains("0 bin pairs with count >="))) {
                    warnings.add("No bin pair passed the original count, observed/expected and FDR thresholds. Fitted AND/XOR tables are available. No loop BEDPE was produced.");
                    return;
                }
            }
            throw new IOException("Original caller exited without a peaks file or a zero-candidate report.");
        }
        script("format","MAPS_peak_formatting.r",List.of("./",id,"2",Integer.toString(bin)));
        promote(peak,peak); promote("summary."+id+".txt","summary."+id+".txt");
        promote(id+".2.sig3Dinteractions.bedpe",id+".2.sig3Dinteractions.bedpe");
    }

    private void format(Path peaks, int bin) throws Exception {
        stageInput(peaks,work.resolve("input.2.peaks"));
        script("format","MAPS_peak_formatting.r",List.of("./","input","2",Integer.toString(bin)));
        promote("input.2.sig3Dinteractions.bedpe","sig3Dinteractions.bedpe");
    }
}
