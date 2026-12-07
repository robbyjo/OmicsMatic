/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

final class DrepOriginal {
    private DrepOriginal() {}
    private static final String SDIST = "8f5f65f4d20a84bdd79a869a181575a867c18847d4348e86d7845677d7faf6b1";
    private static final String SCRIPT_BODY = "a07373dc16b4391d80f4a4dea782ed3f3c137047ba21d17e059af7e09b32321e";
    private static final Map<String,String> MODULES = Map.ofEntries(
        Map.entry("VERSION","8fde0552368c64879b3f23c72df5308bcee45ab7c4226ad2d18efd12d1f2e960"),
        Map.entry("WorkDirectory.py","765155538f8001a42fee132fe44e39291c9c043972a16ebb3c1159640a20161b"),
        Map.entry("__init__.py","ff8bc9246d6f60af1476207a276d637615070a70da16a235356feeef678a7cea"),
        Map.entry("argumentParser.py","af6512ca963ca05d36e63bf25b63bb9667769f437f71a1496d644e57c9626dc1"),
        Map.entry("controller.py","73ba7b295f90fe6aafe95b0d2d707c6ee73e6ef32ab507fa8c3af365e83e4b2a"),
        Map.entry("d_adjust.py","b2e6afac1749f4dee4197210ea1678a696cc0cc4c1bca62a0ceb75360e79a07a"),
        Map.entry("d_analyze.py","929bacb328a1551ca0bb776e210c4f442ab14b5fdffc7c9001459dac5e0448e1"),
        Map.entry("d_bonus.py","b8afe0648f2fc07e004e2abc3aeb058a67434b220171a32f0a6c8fca80420ebf"),
        Map.entry("d_choose.py","a97cd49b5c53cdb2f692003acfc6a2af8871b994b4f10c5dfd0c19d808e08b12"),
        Map.entry("d_cluster.py","f5afdf115d6a83e8a41afa531f14036f5bb35c31c6b46190d9ceb26b3f7f5423"),
        Map.entry("d_evaluate.py","2907d43ec9896bd151ff6161d23edac06f8cd1a30b83ce8a235a143225c93647"),
        Map.entry("d_filter.py","2976b8d1e8628744b06817bcc82894cfad9867aea812ae21429cb6c66ae52cce"),
        Map.entry("d_workflows.py","7ef72d4526d86d04a6b31bd09e2715bf3d68bc160ab5a418bb289adbe87642fb"));
    // 2.6.2 interpolates these names into ANImf / Mash commands without shell quoting.
    private static final Pattern SAFE_NAME = Pattern.compile("[\\p{L}\\p{N}_.+-]+");
    private static final Pattern SAFE_PATH = Pattern.compile("[/\\p{L}\\p{N}_.+-]+");

    record Genome(Path original, Path upstream, String sha256) {}
    static Path regular(Path path,String role) throws IOException {
        path = path.toAbsolutePath().normalize();
        if (!Files.exists(path)) throw new NoSuchFileException(role + " is unavailable at " + path);
        if (!Files.isRegularFile(path)) throw new IOException(role + " must be a regular file: " + path);
        return path;
    }
    static Map<String,Genome> genomes(Path list,Path inputs,String algorithm) throws IOException {
        Map<String,Genome> genomes = new LinkedHashMap<>();
        for (String line : Files.readAllLines(list)) {
            if (line.isBlank()) continue;
            Path original = regular(list.getParent().resolve(line),"Genome FASTA");
            String name = original.getFileName().toString();
            if (genomes.containsKey(name)) throw new IOException("Duplicate genome basename: " + name);
            if (!SAFE_NAME.matcher(name).matches() || algorithm.equals("ANImf") && name.contains("_vs_"))
                throw new IOException("Use an alphanumeric FASTA basename with . _ + or - (ANImf also reserves _vs_): " + name);
            if (name.endsWith(".gz")) throw new IOException("Expand compressed genomes to plain FASTA before running dRep 2.6.2: " + name);
            try (BufferedReader in = Files.newBufferedReader(original)) {
                String header = in.readLine();
                if (header == null || !header.startsWith(">")) throw new IOException("Expected a FASTA header in " + name);
            }
            Path upstream = original;
            if (!SAFE_PATH.matcher(original.toString()).matches()) {
                upstream = inputs.resolve(name);
                try { Files.createLink(upstream,original.toRealPath()); }
                catch (UnsupportedOperationException | IOException noHardlink) { Files.copy(original,upstream); }
            }
            genomes.put(name,new Genome(original,upstream,FollowupSupport.hash(original)));
        }
        if (genomes.isEmpty()) throw new IOException("Supply at least one genome FASTA in --genomes");
        return genomes;
    }
    static Map<String,Object> run(Map<String,String> opts,List<String> flags,boolean dereplicate,Path scratch,
            Path stage,List<String> warnings) throws Exception {
        String algorithm = opts.getOrDefault("algorithm","ANImf");
        String op = dereplicate ? "dereplicate" : "compare";
        Path list = regular(Path.of(FollowupSupport.required(opts,"genomes")),"Genome list");
        String listHash = FollowupSupport.hash(list);
        var genomes = genomes(list,Files.createDirectory(scratch.resolve("inputs")),algorithm);
        Path quality = opts.containsKey("genome-info") ? regular(Path.of(opts.get("genome-info")),"Genome quality table") : null;
        String qualityHash = quality == null ? null : FollowupSupport.hash(quality);
        boolean ignore = FollowupSupport.bool(opts,"ignore-genome-quality",false);
        String defaultDir = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","drep","2.6.2").toString();
        Path prefix = Path.of(opts.getOrDefault("runtime-dir",System.getenv().getOrDefault("DREP_RUNTIME",defaultDir))).toAbsolutePath().normalize();
        Path bin = prefix.resolve("bin");
        Path python = regular(bin.resolve("python"),"Pinned dRep environment's bin/python");
        Path script = regular(bin.resolve("dRep"),"Pinned dRep 2.6.2 bin/dRep");
        if (!Files.isExecutable(python)) throw new NoSuchFileException("Executable environment interpreter " + python);
        if (!SAFE_PATH.matcher(scratch.toString()).matches() || !SAFE_PATH.matcher(bin.toString()).matches())
            throw new IOException("dRep 2.6.2 runs unquoted shell paths internally. Set java.io.tmpdir and --runtime-dir to POSIX locations without whitespace or shell metacharacters");
        String bodyHash;
        try (InputStream raw = new BufferedInputStream(Files.newInputStream(script))) {
            for (int b; (b = raw.read()) >= 0 && b != '\n'; ) { /* pip changes the shebang */ }
            bodyHash = HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(raw.readAllBytes()));
        }
        if (!SCRIPT_BODY.equals(bodyHash)) throw new NoSuchFileException("Restore the unmodified PyPI dRep 2.6.2 bin/dRep entry point at " + script);
        int timeout = opts.containsKey("timeout-seconds") ? Integer.parseInt(opts.get("timeout-seconds")) : 0;
        String path = bin + File.pathSeparator + System.getenv().getOrDefault("PATH","");
        Path probe = stage.resolve("runtime-probe.log");
        int status = execute(List.of(python.toString(),"-I","-B","-c",
                "import importlib.util; print(importlib.util.find_spec('drep').origin)"),scratch,path,probe,30);
        if (status != 0) throw new NoSuchFileException("Restore drep into the selected Python environment. See runtime-probe.log");
        Path pkg = Path.of(Files.readString(probe).strip()).getParent();
        if (pkg == null || !Files.isDirectory(pkg)) throw new NoSuchFileException("Python could not locate dRep 2.6.2");
        for (var e : MODULES.entrySet()) {
            Path p = regular(pkg.resolve(e.getKey()),"Original dRep module");
            if (!e.getValue().equals(FollowupSupport.hash(p))) throw new NoSuchFileException("Restore exact dRep 2.6.2 module " + p);
        }
        List<String> deps = new ArrayList<>(List.of("mash"));
        deps.addAll(algorithm.equals("fastANI") ? List.of("fastANI") : List.of("nucmer","delta-filter"));
        if (dereplicate && quality == null && !ignore) deps.addAll(List.of("checkm","prodigal"));
        Map<String,String> dependencyHashes = new LinkedHashMap<>();
        for (String dep : deps) {
            Path location = executable(dep,path);
            if (!SAFE_PATH.matcher(location.toString()).matches()) throw new IOException("Install " + dep + " at a shell-safe POSIX path for upstream dRep 2.6.2");
            dependencyHashes.put(location.toString(),FollowupSupport.hash(location));
        }
        Path genomeList = scratch.resolve("genomes.txt");
        Files.write(genomeList,genomes.values().stream().map(g -> g.upstream().toString()).toList());
        Path work = scratch.resolve("work");
        List<String> command = new ArrayList<>(List.of(python.toString(),"-I","-B",script.toString(),op,work.toString(),"-g",genomeList.toString()));
        command.addAll(flags);
        if (quality != null) command.addAll(List.of("--genomeInfo",quality.toString()));
        Path log = stage.resolve("runtime.log");
        status = execute(command,scratch,path,log,timeout);
        boolean finished = false;
        String missing = null;
        try (var lines = Files.newBufferedReader(log,StandardCharsets.UTF_8)) {
            for (String line; (line = lines.readLine()) != null;) {
                if (line.contains("dRep " + op + " finished")) finished = true;
                if (line.contains("No module named") || line.contains("cannot import name") ||
                        line.contains("CheckM data") && line.contains("not")) missing = line.strip();
                if (line.contains("Failed to make plot #") || line.contains("GenomeInfo has no values over 1")) warnings.add(line.strip());
            }
        }
        if (status != 0 || !finished) {
            if (missing != null) throw new NoSuchFileException("A dRep runtime prerequisite is unavailable: " + missing);
            throw new IOException("Original dRep did not finish " + op + " (exit " + status + "). Check admitted genome counts, FASTA input, quality identifiers and runtime.log");
        }
        Map<String,Object> report;
        try {
            report = DrepOutputs.inspect(work,genomes,dereplicate,algorithm,warnings);
        } catch (NoSuchFileException missingProduct) {
            throw new IOException("Original workflow omitted a required output: " + missingProduct.getMessage(),missingProduct);
        }
        for (Genome genome : genomes.values()) {
            if (!genome.sha256().equals(FollowupSupport.hash(genome.original()))) throw new IOException("Input FASTA changed: " + genome.original());
        }
        if (!listHash.equals(FollowupSupport.hash(list)) || quality != null && !qualityHash.equals(FollowupSupport.hash(quality)))
            throw new IOException("Genome list or quality table changed during execution");
        if (ignore) warnings.add("Original --ignoreGenomeQuality bypassed completeness and contamination filtering and ranking. Length filtering still applies.");
        report.put("release","2.6.2");
        report.put("original_distribution_sha256",SDIST);
        report.put("original_modules_verified",MODULES.size());
        report.put("runtime_dependencies_sha256",dependencyHashes);
        report.put("algorithm",algorithm);
        report.put("original_arguments",command.subList(4,command.size()));
        report.put("genome_list_sha256",listHash);
        if (quality != null) report.put("genome_quality_sha256",qualityHash);
        Map<String,Object> identity = new LinkedHashMap<>();
        genomes.forEach((name,g) -> identity.put(name,Map.of("path",g.original().toString(),"upstream_path",g.upstream().toString(),"sha256",g.sha256())));
        report.put("input_genomes",identity);
        try {
            DrepOutputs.publish(work,stage,dereplicate);
        } catch (NoSuchFileException missingProduct) {
            throw new IOException("Original output disappeared before publication: " + missingProduct.getMessage(),missingProduct);
        }
        return report;
    }
    private static Path executable(String name,String path) throws IOException {
        for (String entry : path.split(Pattern.quote(File.pathSeparator))) {
            if (entry.isEmpty()) continue;
            Path dir = Path.of(entry);
            if (!dir.isAbsolute()) continue;
            Path exe = dir.resolve(name);
            if (Files.isRegularFile(exe) && Files.isExecutable(exe)) return exe;
        }
        throw new NoSuchFileException("Install " + name + " for the selected dRep workflow or place it on PATH");
    }
    private static int execute(List<String> cmd,Path cwd,String path,Path log,int timeout) throws Exception {
        ProcessBuilder builder = new ProcessBuilder(cmd).directory(cwd.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        var env = builder.environment();
        env.put("PATH",path);
        env.put("PYTHONNOUSERSITE","1");
        env.put("MPLBACKEND","Agg");
        env.put("MPLCONFIGDIR",cwd.resolve("mpl").toString());
        Process process = builder.start();
        try {
            process.getOutputStream().close();
            if (timeout > 0 && !process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("dRep command exceeded its " + timeout + " second timeout");
            return process.waitFor();
        } finally {
            if (process.isAlive()) {
                var children = OwnedProcesses.descendants(process);
                children.forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().waitFor();
            }
        }
    }
}
