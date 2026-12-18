/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Validate a private, prepared P109 runtime and keep all transient input links in scratch. */
final class SvimAsmRuntime {
    static final String V102 = "d977a51d2ca81ee391abc0e36c462cd84784201c69d2efdee71c732d447aaf66";
    static final String V103 = "ccc55822fd070b9cfa468c7f77223319f1acccf91a467543c9d04592c5824b1d";
    static final String TRU = "244b12c3529ccce916aea735c9b180a335042c15ac9f761713399ea9d4ae7e7e";
    final Path work, root;
    final String executable;
    private final String bcftools;
    private final int timeout;
    private final List<AnalysisFileSupport.Pin> inputs = new ArrayList<>();
    private final Map<String,String> sourceHashes = new LinkedHashMap<>();
    private final List<List<String>> commands = new ArrayList<>();

    SvimAsmRuntime(Map<String,String> options, Path root, Path work, Map<String,Object> manifest,
                   String release) throws IOException, InterruptedException {
        this.work = work;
        this.root = root;
        timeout = FollowupSupport.integer(options,"timeout",86400,1,Integer.MAX_VALUE);
        boolean bench = release.equals("4.1.0");
        String tool = bench ? "truvari" : "svim-asm";
        String archive = switch (release) {
            case "1.0.2" -> V102;
            case "1.0.3" -> V103;
            case "4.1.0" -> TRU;
            default -> throw new IOException("Unknown release");
        };
        if (options.getOrDefault("runtime","").isBlank())
            throw new VariantScoreAnalysis.Unavailable("Supply --runtime for "+tool+" "+release);
        Path home = Path.of(options.get("runtime")).toAbsolutePath().normalize();
        var marker = track(home.resolve("runtime.tsv"),false);
        List<String> rows = Files.readAllLines(marker.path());
        if (rows.isEmpty() || !rows.get(0).equals(String.join("\t",tool,release,archive)))
            throw new IOException("Expected "+tool+" "+release+". Check prepare.py and --runtime");
        String launcher = "bin/"+tool;
        String modules = "lib/python3.12/site-packages/"+tool.replace('-','_')+"/";
        var expected = new HashSet<>(List.of(launcher,"bin/python","dependencies.txt"));
        Path directory = home.resolve(modules);
        if (!Files.isDirectory(directory))
            throw new VariantScoreAnalysis.Unavailable("Restore "+directory);
        try (var paths = Files.walk(directory)) {
            for (Path p : paths.filter(f->f.toString().endsWith(".py")).toList()) {
                String name = home.relativize(p).toString().replace('\\','/');
                if (!name.substring(modules.length()).matches("(?:[A-Za-z0-9_]+/)*[A-Za-z0-9_]+\\.py"))
                    throw new IOException("Unexpected module "+name);
                expected.add(name);
            }
        }
        if (!expected.contains(modules+"__init__.py") ||
                !expected.contains(modules+(bench ? "bench.py" : "SVIM_COLLECT.py")))
            throw new IOException("Incomplete "+tool+" installation");
        for (String line : rows.subList(1,rows.size())) {
            String[] cols = line.split("\t",-1);
            if (cols.length != 2 || !expected.remove(cols[1]))
                throw new IOException("Unexpected or missing file in runtime receipt");
            var pin = track(home.resolve(cols[1]),cols[1].endsWith("/__init__.py"));
            if (!pin.sha256().equals(cols[0])) throw new IOException("Changed runtime file "+cols[1]);
        }
        if (!expected.isEmpty()) throw new IOException("Incomplete "+tool+" runtime receipt");
        executable = home.resolve(launcher).toString();
        if (!Files.isExecutable(home.resolve(launcher)) || !Files.isExecutable(home.resolve("bin/python")))
            throw new VariantScoreAnalysis.Unavailable("Check interpreter and launcher permissions");
        manifest.put("program",tool);
        manifest.put("version",release);
        manifest.put("distribution_sha256",archive);
        manifest.put("runtime_receipt_sha256",marker.sha256());
        manifest.put("source_sha256",sourceHashes);
        manifest.put("commands",commands);
        Path bc = bcftools(options);
        bcftools = bc.toString();
        manifest.put("bcftools_sha256",track(bc,false).sha256());
        run(List.of(executable,bench ? "version" : "--version"),"version",true);
        if (!Files.readString(root.resolve("version.log")).strip().equals((bench ? "Truvari v" : "svim-asm ")+release))
            throw new IOException("Wrong runtime version. Check version.log");
        run(List.of(bcftools,"--version"),"bcftools",true);
        String version = Files.readString(root.resolve("bcftools.log")).lines().findFirst().orElse("");
        if (!version.startsWith("bcftools ")) throw new IOException("Check bcftools.log");
        manifest.put("bcftools_version",version);
    }

    private static Path bcftools(Map<String,String> o) throws IOException {
        if (o.containsKey("bcftools")) {
            Path path = Path.of(o.get("bcftools")).toAbsolutePath().normalize();
            if (Files.isRegularFile(path) && Files.isExecutable(path)) return path;
        } else {
            for (String dir : System.getenv().getOrDefault("PATH","").split(File.pathSeparator)) {
                if (!Path.of(dir).isAbsolute()) continue;
                Path path = Path.of(dir).resolve("bcftools");
                if (Files.isRegularFile(path) && Files.isExecutable(path)) return path;
            }
        }
        throw new VariantScoreAnalysis.Unavailable("Supply an executable --bcftools path or install BCFtools on PATH");
    }

    private AnalysisFileSupport.Pin track(Path file,boolean marker) throws IOException {
        var pin = marker ? CropSvCli.packageMarker(file) : AnalysisFileSupport.Pin.read(file);
        inputs.add(pin);
        return pin;
    }
    void verify() throws IOException {
        for (var p : inputs) {
            p.check();
            if (!FollowupSupport.hash(p.path()).equals(p.sha256())) throw new IOException("Changed input or runtime");
        }
    }
    Path link(Path file, String name) throws IOException {
        var p = track(file.toAbsolutePath().normalize(),false);
        sourceHashes.put(name,p.sha256());
        return Files.createSymbolicLink(work.resolve(name),p.path());
    }
    void run(List<String> args, String step, boolean prerequisite) throws IOException, InterruptedException {
        commands.add(List.copyOf(args));
        CropSvCli.execute(args,work,root.resolve(step+".log"),prerequisite ? Math.min(60,timeout) : timeout,prerequisite);
    }
    void sort(String original,String sorted,String step) throws IOException, InterruptedException {
        run(List.of(bcftools,"sort","-Oz","-o",sorted,original),step+"-sort",false);
        run(List.of(bcftools,"index","-t",sorted),step+"-index",false);
        requireOutput(work.resolve(sorted));
        requireOutput(work.resolve(sorted+".tbi"));
    }
    static void requireOutput(Path file) throws IOException {
        if (!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS) || Files.size(file) == 0)
            throw new IOException("Expected nonempty "+file.getFileName()+". Check step logs");
    }
}
