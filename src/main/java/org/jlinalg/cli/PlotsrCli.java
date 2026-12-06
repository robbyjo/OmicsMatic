/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.*;
import java.util.concurrent.TimeUnit;
import javax.xml.stream.XMLInputFactory;
import javax.xml.stream.XMLStreamConstants;

final class PlotsrCli {
    private PlotsrCli() { }
    private static final String HELP = """
        plotsr render --genomes GENOMES.txt (--sr SYRI.out ... | --bp PAIRS.bedpe ...) --out NEW_DIR
        plotsr inspect --genomes GENOMES.txt (--sr SYRI.out ... | --bp PAIRS.bedpe ...) --out NEW_DIR
        plotsr draw --genomes GENOMES.txt (--sr SYRI.out ... | --bp PAIRS.bedpe ...) --out NEW_DIR
        Repeat --sr or --bp in adjacent-genome order. Use --chr ID repeatedly to select chromosomes.
        Selection: --chrord FILE, --chrname FILE, --reg GENOME:CHR:START-END, --rtr, --itx,
          --nosyn, --noinv, --notr, --nodup, -s MIN_SIZE, -R.
        Original rendering: --markers FILE, --tracks FILE, --cfg FILE, -v, -f FONT_SIZE,
          -H HEIGHT, -W WIDTH, -S SPACING, -d DPI, --format pdf|png|svg (default pdf),
          --filename NAME.ext, --python PYTHON, --timeout-seconds N, --log DEBUG|INFO|WARN.
        Use --input-root DIR for relative paths inside genome and track lists.
        The original plotsr 1.0.0 writes plot.ext in the new directory. Inspect and draw use native Java.
        SKIP3 identifies missing inputs or software. Check WARNINGS.md for the remedy.
        """;
    private static final Set<String> FLAGS = Set.of("itx","rtr","nosyn","noinv","notr","nodup","R","v");
    private static final Set<String> VALUES = Set.of("genomes","sr","bp","chr","reg","chrord","chrname","markers","tracks","cfg",
            "s","f","H","W","S","d","format","filename","out","python","input-root","timeout-seconds","log");
    private static final List<String> INPUT_OPTIONS = List.of("genomes","tracks","markers","chrord","chrname","cfg");

    record Request(Map<String,String> options, List<Path> pairFiles, boolean bedpe, List<String> chromosomes) { }

    static Request parse(String[] arguments) {
        Map<String,String> options = new LinkedHashMap<>();
        List<Path> pairs = new ArrayList<>();
        List<String> chromosomes = new ArrayList<>();
        String format = null;
        for (int i=0; i<arguments.length; i++) {
            String token=arguments[i];
            String key=optionKey(token);
            if (key==null) throw new IllegalArgumentException("Unknown plotsr option "+token);
            String value="true";
            if (!FLAGS.contains(key)) {
                if (++i==arguments.length || optionKey(arguments[i])!=null || arguments[i].startsWith("--") || arguments[i].isBlank())
                    throw new IllegalArgumentException(token+" requires a value");
                value=arguments[i];
            }
            if (key.equals("sr") || key.equals("bp")) {
                if (format!=null && !format.equals(key)) throw new IllegalArgumentException("Choose one of --sr and --bp for the whole chain");
                format=key; pairs.add(absolute(value));
            } else if (key.equals("chr")) {
                chromosomes.add(value);
            } else if (options.putIfAbsent(key,value)!=null) {
                throw new IllegalArgumentException("Duplicate option "+token);
            }
        }
        FollowupSupport.required(options,"out");
        FollowupSupport.required(options,"genomes");
        if (pairs.isEmpty()) throw new IllegalArgumentException("Supply --sr or --bp for each adjacent genome pair");
        if (!chromosomes.isEmpty() && (options.containsKey("reg") || options.containsKey("chrord")))
            throw new IllegalArgumentException("--chr cannot be combined with --reg or --chrord");
        if (options.containsKey("rtr") && !options.containsKey("reg")) throw new IllegalArgumentException("--rtr needs --reg");
        return new Request(Collections.unmodifiableMap(options),List.copyOf(pairs),"bp".equals(format),List.copyOf(chromosomes));
    }

    private static String optionKey(String token) {
        if (!token.startsWith("-")) return null;
        String key=token.startsWith("--") ? token.substring(2) : token.substring(1);
        if (!(FLAGS.contains(key) || VALUES.contains(key))) return null;
        if (token.startsWith("--") == (key.length()==1)) return null;
        return key;
    }

    private static Path absolute(String value) { return Path.of(value).toAbsolutePath().normalize(); }

    static Path nestedPath(Path manifest, String declared, Map<String,String> options) {
        Path name=Path.of(declared);
        if (name.isAbsolute()) return name.normalize();
        if (options.containsKey("input-root")) return absolute(options.get("input-root")).resolve(name).normalize();
        Path cwd=name.toAbsolutePath().normalize();
        return Files.exists(cwd) ? cwd : manifest.toAbsolutePath().getParent().resolve(name).normalize();
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) { out.print(HELP); return 0; }
        String[] options=Arrays.copyOfRange(args,1,args.length);
        if (args[0].equals("draw")) return PlotsrInspectCli.draw(options,out,err);
        if (args[0].equals("inspect")) return PlotsrInspectCli.run(options,out,err);
        if (args[0].equals("render") && Arrays.asList(options).contains("--help")) { out.print(HELP); return 0; }
        try {
            if (!args[0].equals("render")) throw new IllegalArgumentException("Choose plotsr render, inspect or draw");
            Request request=parse(options);
            int[] code={0};
            FollowupSupport.externalTransaction(request.options(),"plotsr-render",(stage,manifest)-> {
                Path work=Files.createDirectory(stage.resolve("work"));
                try {
                    code[0]=render(request,stage,work,manifest);
                } catch (NoSuchFileException missing) {
                    code[0]=3; warn(stage,"SKIP3. Supply the missing input "+missing.getFile()+" and retry in a new directory.");
                } catch (IOException | IllegalArgumentException failure) {
                    code[0]=2; warn(stage,"FAIL2. "+failure.getMessage()+" Check the inputs and options, then retry in a new directory.");
                } finally {
                    deleteWork(work);
                }
                manifest.put("analysis_status",code[0]==3?"skipped":code[0]!=0?"failed":
                        Files.exists(stage.resolve("WARNINGS.md"))?"completed-with-warnings":"completed");
            });
            Path warning=absolute(request.options().get("out")).resolve("WARNINGS.md");
            if (Files.isRegularFile(warning)) err.print(Files.readString(warning));
            if (code[0]==0) out.println("Wrote plotsr figure to "+request.options().get("out"));
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". Check plotsr --help and choose a new output directory.");
            return 2;
        }
    }

    static String outputName(Map<String,String> options) {
        String name=options.get("filename"), format=options.get("format");
        if (name!=null && !name.matches("[A-Za-z0-9][A-Za-z0-9._ -]*\\.(?:png|svg|pdf)"))
            throw new IllegalArgumentException("--filename needs a simple .png, .svg or .pdf basename");
        if (format==null) format=name==null ? "pdf" : name.substring(name.lastIndexOf('.')+1);
        if (!Set.of("png","svg","pdf").contains(format) || (name!=null && !name.endsWith("."+format)))
            throw new IllegalArgumentException("--format must be pdf, png or svg and agree with --filename");
        return name==null?"plot."+format:name;
    }

    private static void capture(Path path, Map<Path,String> hashes) throws IOException {
        if (hashes.containsKey(path)) return;
        if (!Files.exists(path)) throw new NoSuchFileException(path.toString());
        if (!Files.isRegularFile(path) || !Files.isReadable(path)) throw new IOException("Unreadable scientific input "+path);
        hashes.put(path,FollowupSupport.hash(path));
    }

    static int stageList(Path original, Path staged, Map<String,String> options, Map<Path,String> hashes) throws IOException {
        capture(original,hashes);
        int count=0;
        try (var reader=Files.newBufferedReader(original); var writer=Files.newBufferedWriter(staged)) {
            for (String line; (line=reader.readLine())!=null;) {
                if (!line.startsWith("#") && !(line.isBlank() && staged.getFileName().toString().equals("genomes.tsv"))) {
                    int tab=line.indexOf('\t');
                    if (tab<1 || line.substring(tab+1).isBlank()) throw new IOException("Expected tab-separated path and name in "+original+" at row "+(count+1));
                    Path file=nestedPath(original,line.substring(0,tab),options);
                    capture(file,hashes);
                    line=file+line.substring(tab);
                    count++;
                }
                writer.write(line); writer.newLine();
            }
        }
        return count;
    }

    private static int render(Request request, Path stage, Path work, Map<String,Object> manifest) throws Exception {
        Map<String,String> options=request.options();
        String name=outputName(options);
        int timeout=options.containsKey("timeout-seconds") ? FollowupSupport.integer(options,"timeout-seconds",0,1,Integer.MAX_VALUE) : 0;
        String level=options.getOrDefault("log","WARN");
        if (!Set.of("WARN","INFO","DEBUG").contains(level)) throw new IllegalArgumentException("--log must be WARN, INFO or DEBUG");
        if (options.containsKey("input-root") && !Files.isDirectory(absolute(options.get("input-root"))))
            throw new NoSuchFileException(absolute(options.get("input-root")).toString());
        Map<Path,String> inputs=new LinkedHashMap<>();
        List<String> original=new ArrayList<>();
        for (Path path:request.pairFiles()) {
            capture(path,inputs); original.add(request.bedpe()?"--bp":"--sr"); original.add(path.toString());
        }
        for (String key:INPUT_OPTIONS) {
            if (!options.containsKey(key)) continue;
            Path path=absolute(options.get(key));
            if (key.equals("genomes") || key.equals("tracks")) {
                Path staged=work.resolve(key+".tsv");
                int count=stageList(path,staged,options,inputs);
                if (key.equals("genomes") && count!=request.pairFiles().size()+1)
                    throw new IOException("Expected one more genome than pair files, got "+count+" genomes and "+request.pairFiles().size()+" pair files");
                path=staged;
            } else capture(path,inputs);
            original.add("--"+key); original.add(path.toString());
        }
        for (String chr:request.chromosomes()) { original.add("--chr"); original.add(chr); }
        for (var option:options.entrySet()) {
            String key=option.getKey();
            if (FLAGS.contains(key)) original.add((key.length()==1?"-":"--")+key);
            if (Set.of("s","f","H","W","S","d","reg").contains(key)) {
                original.add((key.length()==1?"-":"--")+key); original.add(option.getValue());
            }
        }
        Path figure=work.resolve(name), originalLog=stage.resolve("plotsr.log"), console=stage.resolve("render.log");
        original.addAll(List.of("-b","agg","--log",level,"--lf",originalLog.toString(),"-o",figure.toString()));
        manifest.put("pair_files",request.pairFiles().stream().map(Path::toString).toList());
        manifest.put("pair_format",request.bedpe()?"bedpe":"syri"); manifest.put("chromosomes",request.chromosomes());
        Map<String,String> recorded=new LinkedHashMap<>();
        inputs.forEach((p,h)->recorded.put(p.toString(),h)); manifest.put("scientific_input_sha256",recorded);
        manifest.put("original_arguments",original);
        Path driver=work.resolve("render.py");
        try (var resource=PlotsrCli.class.getResourceAsStream("/org/jlinalg/omics/plotsr/render.py")) {
            if (resource==null) throw new IOException("The packaged original plotsr driver is missing");
            Files.copy(resource,driver);
        }
        String python=FollowupSupport.executable(options.getOrDefault("python",System.getenv().getOrDefault("PLOTSR_PYTHON","python")));
        List<String> cmd=new ArrayList<>(List.of(python,"-B",driver.toString(),stage.toString()));
        cmd.addAll(original);
        var builder=new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(console.toFile());
        builder.environment().put("MPLBACKEND","agg");
        builder.environment().put("MPLCONFIGDIR",work.resolve("matplotlib").toString());
        Process child;
        try { child=builder.start(); }
        catch (IOException missing) {
            warn(stage,"SKIP3. Cannot start "+python+". Supply --python for the documented plotsr 1.0.0 installation and retry in a new directory.");
            return 3;
        }
        int exit;
        try {
            if (timeout==0) child.waitFor();
            else if (!child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("plotsr exceeded --timeout-seconds. Inspect render.log");
            exit=child.exitValue();
        } finally {
            if (child.isAlive()) {
                OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly().onExit().join();
            }
        }
        manifest.put("driver_exit",exit);
        String issue=diagnostic(originalLog,console);
        if (exit!=0 || !Files.isRegularFile(figure)) {
            int code=exit==3 ? 3 : 2;
            String cause=code==3 ? "Install the pinned plotsr 1.0.0 environment and select it with --python." :
                    "Check genome order, chromosome names, coordinate bounds and the requested plotting options.";
            warn(stage,(code==3?"SKIP3. ":"FAIL2. ")+"plotsr exited "+exit+(Files.isRegularFile(figure)?".":" without a figure.")
                    +" "+issue+" "+cause+" See plotsr.log and render.log. Retry in a new directory.");
            return code;
        }
        Path identity=stage.resolve("runtime.json");
        if (!Files.isRegularFile(identity)) throw new IOException("The original runtime supplied no version or source identity");
        var runtime=com.google.gson.JsonParser.parseString(Files.readString(identity)).getAsJsonObject();
        if (!"1.0.0".equals(runtime.get("version").getAsString()) ||
                !"ce7641710f2f76ee6c09e1502a796a17b583f06f".equals(runtime.get("commit").getAsString()))
            throw new IOException("The rendering process identified an unexpected plotsr version");
        verifyFigure(figure);
        verifyInputs(inputs);
        if (!issue.isEmpty()) warn(stage,"plotsr produced a figure with an upstream diagnostic. "+issue+" Inspect plotsr.log and render.log before interpreting it.");
        if (Files.isRegularFile(work.resolve("plotsr_available_font_names.txt")))
            Files.move(work.resolve("plotsr_available_font_names.txt"),stage.resolve("plotsr_available_font_names.txt"));
        Files.move(figure,stage.resolve(name)); return 0;
    }

    static void verifyInputs(Map<Path,String> expected) throws IOException {
        for (var input:expected.entrySet()) {
            Path path=input.getKey();
            String actual;
            try {
                actual=FollowupSupport.hash(path);
            } catch (IOException failure) {
                throw new IOException("Scientific input became unreadable during rendering: "+path,failure);
            }
            if (!actual.equals(input.getValue())) throw new IOException("Scientific input changed during rendering: "+path);
        }
    }

    private static String diagnostic(Path... logs) throws IOException {
        String best=""; int priority=0;
        for (Path path:logs) {
            if (!Files.isRegularFile(path)) continue;
            try (var reader=Files.newBufferedReader(path)) {
                for (String line; (line=reader.readLine())!=null;) {
                    String lower=line.toLowerCase(Locale.ROOT);
                    int rank=lower.contains("skip3.") || lower.matches(".*(?:error|exception):.*")?3:
                            lower.contains("error")?2:lower.contains("warning")?1:0;
                    if (rank>0 && rank>=priority) {
                        best=line.substring(0,Math.min(600,line.length())).strip(); priority=rank;
                    }
                }
            }
        }
        return best;
    }

    static void verifyFigure(Path file) throws Exception {
        String name=file.getFileName().toString();
        if (name.endsWith(".svg")) {
            var factory=XMLInputFactory.newFactory();
            factory.setProperty(XMLInputFactory.SUPPORT_DTD,false);
            factory.setProperty("javax.xml.stream.isSupportingExternalEntities",false);
            try (var stream=Files.newInputStream(file)) {
                var xml=factory.createXMLStreamReader(stream);
                boolean svg=false, graphics=false;
                while (xml.hasNext()) if (xml.next()==XMLStreamConstants.START_ELEMENT) {
                    if (!svg) {
                        if (!xml.getLocalName().equals("svg")) throw new IOException("Output is not SVG");
                        svg=true;
                    } else if (Set.of("path","rect","circle","line","polygon","polyline","image","use").contains(xml.getLocalName())) graphics=true;
                }
                xml.close();
                if (!graphics) throw new IOException("SVG lacks plot graphics");
            } catch (javax.xml.stream.XMLStreamException e) { throw new IOException("Invalid SVG figure",e); }
            return;
        }
        try (var input=new RandomAccessFile(file.toFile(),"r")) {
            long size=input.length();
            if (size<24) throw new IOException("Incomplete "+name);
            if (name.endsWith(".png")) {
                if (input.readLong()!=0x89504e470d0a1a0aL || input.readInt()!=13 || input.readInt()!=0x49484452 ||
                        input.readInt()<=0 || input.readInt()<=0) throw new IOException("Invalid PNG signature or dimensions");
                input.seek(size-12);
                if (input.readInt()!=0 || input.readInt()!=0x49454e44 || input.readInt()!=0xae426082) throw new IOException("Incomplete PNG output");
            } else {
                byte[] signature=new byte[5]; input.readFully(signature);
                if (!"%PDF-".equals(new String(signature,StandardCharsets.US_ASCII))) throw new IOException("Invalid PDF signature");
                int n=(int)Math.min(size,1024);
                byte[] tail=new byte[n]; input.seek(size-n); input.readFully(tail);
                if (!new String(tail,StandardCharsets.ISO_8859_1).stripTrailing().endsWith("%%EOF")) throw new IOException("Incomplete PDF output");
            }
        }
    }

    private static void warn(Path stage,String message) throws IOException { Files.writeString(stage.resolve("WARNINGS.md"),message+"\n"); }

    private static void deleteWork(Path root) throws IOException {
        Files.walkFileTree(root,new SimpleFileVisitor<>() {
            @Override public FileVisitResult visitFile(Path file,BasicFileAttributes attrs) throws IOException {
                Files.delete(file); return FileVisitResult.CONTINUE;
            }
            @Override public FileVisitResult postVisitDirectory(Path dir,IOException e) throws IOException {
                if (e!=null) throw e;
                Files.delete(dir); return FileVisitResult.CONTINUE;
            }
        });
    }
}
