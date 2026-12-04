/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;
import javax.imageio.ImageIO;
import org.jlinalg.gprofiler.GprofilerJson;
import static org.jlinalg.cli.FollowupSupport.*;

/** Headless map/model rendering and original PAE-domain assignment using a private installation. */
final class ChimeraXCli {
    private static final String SETUP="Use a licensed ChimeraX 1.6.1 installation with offscreen support. Select its launcher with --executable. See docs/chimerax.md.";
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String message) {super(message+" "+SETUP);}
    }
    private ChimeraXCli() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    chimerax --method scene --structure MODEL.cif [--map DENSITY.map.gz] [--level VALUE] --out NEW_DIR
                    chimerax --method domains --structure PREDICTION.pdb --pae ERROR.json --out NEW_DIR
                      Domains: --cutoff 5 --resolution 0.5 --min-size 10 (ChimeraX 1.6.1 defaults).
                      --executable PATH --library-dir DIR --width 960 --height 720 --timeout-minutes 45
                      Outputs an offscreen PNG, residue coordinates, domain or sampled density values, and resolved settings.
                    """);
            return 0;
        }
        try {
            var o=options(args,Set.of("method","structure","map","pae","level","cutoff","resolution","min-size",
                    "executable","library-dir","width","height","timeout-minutes","out"));
            String method=required(o,"method");
            if (!Set.of("scene","domains").contains(method)) throw new IOException("Choose scene or domains.");
            boolean domains=method.equals("domains");
            if (domains && (o.containsKey("map") || o.containsKey("level"))) throw new IOException("Use the scene method for density maps.");
            if (!domains && !Collections.disjoint(o.keySet(),Set.of("pae","cutoff","resolution","min-size")))
                throw new IOException("Use the domains method for PAE options.");
            if (o.containsKey("level") && !o.containsKey("map")) throw new IOException("A contour level requires a map.");
            var request=new LinkedHashMap<String,Object>();
            request.put("method",method);
            int width=integer(o,"width",960,128,4096), height=integer(o,"height",720,128,4096);
            request.put("width",width); request.put("height",height);
            if (o.containsKey("level")) request.put("level",number(o,"level",0));
            if (domains) {
                double cutoff=number(o,"cutoff",5),resolution=number(o,"resolution",0.5);
                if (cutoff<=0 || resolution<=0) throw new IOException("Cutoff and resolution must be positive.");
                request.put("cutoff",cutoff);request.put("resolution",resolution);
                request.put("min_size",integer(o,"min-size",10,1,100000));
            }
            var inputs=new LinkedHashMap<Path,String>();
            addInput(request,o,inputs,"structure",Set.of(".pdb",".cif",".mmcif"));
            if (domains) addInput(request,o,inputs,"pae",Set.of(".json"));
            if (o.containsKey("map")) addInput(request,o,inputs,"map",Set.of(".map",".mrc",".ccp4"));
            int minutes=integer(o,"timeout-minutes",45,1,1440);
            int[] code={0};
            externalTransaction(o,"chimerax",(dir,manifest) -> {
                var work=Files.createDirectory(dir.resolve("work"));
                try {
                    var results=Files.createDirectory(work.resolve("results"));
                    request.put("output",results.toString());
                    execute(o,request,work,results,dir,minutes);
                    var png=ImageIO.read(results.resolve("view.png").toFile());
                    if (png==null || png.getWidth()!=width || png.getHeight()!=height)
                        throw new IOException("Incomplete offscreen image. Inspect ChimeraX.log and the graphics setup.");
                    for (String key : domains ? List.of("residues.tsv","domains.tsv","summary.json") : List.of("residues.tsv","summary.json"))
                        if (Files.size(results.resolve(key))==0) throw new IOException("Empty runtime output: "+key);
                    RegenieRuntime.verify(inputs);
                    Files.delete(results.resolve("complete"));
                    Files.move(results,dir.resolve("results"));
                    manifest.put("analysis_status","completed");
                    manifest.put("runtime","ChimeraX 1.6.1");
                } catch (Exception e) {
                    code[0]=e instanceof Unavailable ? 3 : 2;
                    String notice="WARNINGS AND REQUIRED ACTIONS\n\n"+(code[0]==3?"SKIPPED. ":"ERROR. ")+e.getMessage()+
                            "\nInspect ChimeraX.log when present and retry in a new output directory.\n";
                    manifest.put("analysis_status",code[0]==3?"skipped":"failed");
                    Files.writeString(dir.resolve("WARNINGS.md"),notice);err.print(notice);
                } finally {
                    try (var paths=Files.walk(work)) {
                        for (Path p:paths.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
                var sources=new LinkedHashMap<String,String>();inputs.forEach((p,h)->sources.put(p.toString(),h));
                manifest.put("source_sha256",sources);
            });
            return code[0];
        } catch (Exception e) {err.println("ERROR. "+e.getMessage());return 2;}
    }

    private static void addInput(Map<String,Object> request,Map<String,String> options,
                                 Map<Path,String> hashes,String key,Set<String> suffixes) throws IOException {
        Path p=Path.of(required(options,key)).toRealPath();
        String name=p.getFileName().toString().toLowerCase(Locale.ROOT);
        if (!key.equals("pae") && name.endsWith(".gz")) name=name.substring(0,name.length()-3);
        boolean matched=false;
        for (String end:suffixes) if (name.endsWith(end)) matched=true;
        if (!Files.isRegularFile(p) || !matched) throw new IOException("Use a local "+key+" file in a supported data format.");
        request.put(key,p.toString());hashes.put(p,hash(p));
    }

    private static void execute(Map<String,String> o,Map<String,Object> request,Path work,Path results,Path dir,int minutes) throws Exception {
        Path script=work.resolve("study.py");
        try (var source=ChimeraXCli.class.getResourceAsStream("chimerax-study.py")) {
            if (source==null) throw new IOException("Packaged ChimeraX study script is missing.");
            Files.copy(source,script);
        }
        var localRequest=new LinkedHashMap<>(request);
        for (String key:List.of("structure","map")) {
            if (!request.containsKey(key)) continue;
            Path input=Path.of((String)request.get(key));
            String name=input.getFileName().toString().toLowerCase(Locale.ROOT);
            if (!name.endsWith(".gz")) continue;
            String plain=name.substring(0,name.length()-3);
            Path expanded=work.resolve(key+plain.substring(plain.lastIndexOf('.')));
            try (var source=new GZIPInputStream(Files.newInputStream(input))) {Files.copy(source,expanded);}
            localRequest.put(key,expanded.toString());
        }
        Path config=work.resolve("request.json");Files.write(config,GprofilerJson.write(localRequest,2_000_000));
        Path base=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","chimerax");
        Path known=base.resolve("1.6.1/usr/lib/ucsf-chimerax/bin/ChimeraX");
        String command=o.getOrDefault("executable",Files.isExecutable(known)?known.toString():"ChimeraX");
        var builder=new ProcessBuilder(executable(command),"--offscreen","--exit",script.toString())
                .directory(work.toFile()).redirectErrorStream(true).redirectOutput(dir.resolve("ChimeraX.log").toFile());
        var env=builder.environment();
        env.put("OMICSMATIC_CHIMERAX_REQUEST",config.toString());
        env.put("OPENBLAS_NUM_THREADS","1");
        String lib=o.get("library-dir");
        Path shared=base.resolve("ubuntu-graphics/usr/lib/x86_64-linux-gnu");
        if (lib==null && command.equals(known.toString()) && Files.isDirectory(shared)) lib=shared.toString();
        if (lib!=null) {
            Path location=Path.of(lib).toAbsolutePath().normalize();
            if (!Files.isDirectory(location)) throw new Unavailable("The selected graphics library directory does not exist.");
            env.merge("LD_LIBRARY_PATH",location.toString(),(old,added)->added+File.pathSeparator+old);
        }
        Process p;
        try {p=builder.start();} catch (IOException e) {throw new Unavailable("The ChimeraX launcher could not start.");}
        try {
            if (!p.waitFor(minutes,TimeUnit.MINUTES)) throw new IOException("ChimeraX timed out.");
            if (Files.isRegularFile(results.resolve("unavailable.txt")))
                throw new Unavailable(Files.readString(results.resolve("unavailable.txt")).strip());
            if (!Files.isRegularFile(results.resolve("complete"))) {
                try (var lines=Files.lines(dir.resolve("ChimeraX.log"))) {
                    if (lines.anyMatch(s->s.contains("error while loading shared libraries") ||
                            s.contains("cannot open shared object file") || s.contains("No module named 'OpenGL'")))
                        throw new Unavailable("An upstream runtime library is missing. Use the dependency named in ChimeraX.log.");
                }
            }
            if (Files.isRegularFile(results.resolve("error.txt"))) throw new IOException(Files.readString(results.resolve("error.txt")).strip());
            if (p.exitValue()!=0 || !Files.isRegularFile(results.resolve("complete")))
                throw new IOException("ChimeraX did not finish. Check input compatibility and offscreen graphics libraries.");
        } finally {
            if (p.isAlive()) {p.descendants().forEach(ProcessHandle::destroyForcibly);p.destroyForcibly();p.waitFor();}
        }
    }
}
