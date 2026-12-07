/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

final class FineStructureOriginal {
    static final List<String> MATRIX_SUFFIXES = List.of(".chunkcounts.out",".regionchunkcounts.out",
        ".regionsquaredchunkcounts.out",".chunklengths.out",".mutationprobs.out");
    private static final Pattern VERSION = Pattern.compile("(?im)^\\s*(?:fs|fineSTRUCTURE)(?:\\s+version)?[ :]+v?(\\d+\\.\\d+\\.\\d+)(?:[\\s,;]|$)");
    private final String operation;
    private final Map<String,String> options;
    private final Map<String,Path> inputs;
    private final List<Path> roots;

    private FineStructureOriginal(String operation, Map<String,String> options,
                                 Map<String,Path> inputs, List<Path> roots) {
        this.operation = operation;
        this.options = options;
        this.inputs = inputs;
        this.roots = roots;
    }

    private static Path regular(Path input) throws NoSuchFileException {
        Path file = input.toAbsolutePath().normalize();
        if (!Files.isRegularFile(file) || !Files.isReadable(file)) throw new NoSuchFileException("Missing readable input " + file);
        return file;
    }

    static FineStructureOriginal prepare(String operation, Map<String,String> options) throws IOException {
        var inputs = new LinkedHashMap<String,Path>();
        for (String key : List.of("phase","ids","recomb","counts","mcmc","initial-state","paintings","state","populations"))
            if (options.containsKey(key)) inputs.put(key,regular(Path.of(options.get(key))));
        var roots = new ArrayList<Path>();
        if (operation.equals("combine-original")) {
            Path list = inputs.get("paintings");
            Set<Path> distinct = new HashSet<>();
            for (String line : Files.readAllLines(list)) {
                String item = line.trim();
                if (item.isEmpty() || item.startsWith("#")) continue;
                Path prefix = list.getParent().resolve(item).normalize();
                if (!distinct.add(prefix)) throw new IOException("Duplicate painting prefix " + prefix);
                roots.add(prefix);
                for (String suffix : MATRIX_SUFFIXES)
                    inputs.put("painting-" + roots.size() + suffix,regular(Path.of(prefix + suffix)));
            }
            if (roots.isEmpty()) throw new IOException("The painting list contains no input prefixes");
        }
        return new FineStructureOriginal(operation,Map.copyOf(options),inputs,List.copyOf(roots));
    }

    Map<String,String> hashes() throws IOException {
        Map<String,String> result = new LinkedHashMap<>();
        for (var entry : inputs.entrySet()) result.put(entry.getKey(),FollowupSupport.hash(entry.getValue()));
        return result;
    }

    List<String> arguments(Path executable, Path products) {
        ArrayList<String> args = new ArrayList<>();
        args.add(executable.toString());
        switch (operation) {
            case "extract-original" -> {
                boolean coincidence = options.get("extract").equals("coincidence");
                args.addAll(List.of("-X","-Y","-e",coincidence ? "meancoincidence" : "X2",inputs.get("counts").toString(),
                    inputs.get("state").toString(),products.resolve(coincidence ? "meancoincidence.csv" : "X2.csv").toString()));
            }
            case "paint-original" -> {
                boolean standalone = FineStructureStandaloneRuntime.PAINTER.equals(options.get("release"));
                if (!standalone) args.add("cp");
                args.addAll(List.of("-g",inputs.get("phase").toString(),"-t",inputs.get("ids").toString()));
                if (inputs.containsKey("populations")) args.addAll(List.of("-f",inputs.get("populations").toString()));
                else args.add("-a");
                args.addAll(List.of(options.getOrDefault("recipient-first","0"),options.getOrDefault("recipient-last","0")));
                if (inputs.containsKey("recomb")) args.addAll(List.of("-r",inputs.get("recomb").toString()));
                else args.add("-u");
                number(args,"ne","-n");
                number(args,"mutation","-M");
                number(args,"em-iterations","-i");
                number(args,"samples","-s");
                number(args,"region-size","-k");
                number(args,"seed","-S");
                flag(args,"estimate-ne","-in");
                flag(args,"estimate-mutation","-iM");
                flag(args,"haploid","-j");
                args.addAll(List.of("-o",standalone ? "paint" : products.resolve("paint").toString()));
            }
            case "combine-original" -> {
                if (!FineStructureStandaloneRuntime.COMBINER.equals(options.get("release"))) args.add("combine");
                args.addAll(List.of("-o",products.resolve("combined").toString()));
                if (inputs.containsKey("ids")) args.addAll(List.of("-i",inputs.get("ids").toString()));
                roots.forEach(p -> args.add(p.toString()));
            }
            case "mcmc-original", "tree-original" -> {
                boolean tree = operation.equals("tree-original");
                boolean historical = "0.0.2".equals(options.get("release"));
                if (!historical) args.add("fs");
                if (historical && !tree) args.addAll(List.of("-m","oMCMC"));
                if (tree) args.addAll(List.of("-m","T"));
                args.addAll(List.of("-X","-Y"));
                number(args,"seed","-s");
                number(args,"cfactor","-c");
                if (tree) {
                    number(args,"iterations","-x");
                    number(args,"comparisons","-t");
                } else {
                    number(args,"burnin","-x");
                    number(args,"iterations","-y");
                    number(args,"thin","-z");
                }
                args.add(inputs.get("counts").toString());
                if (tree) args.add(inputs.get("mcmc").toString());
                if (inputs.containsKey("initial-state")) args.add(inputs.get("initial-state").toString());
                args.add(products.resolve(tree ? "tree.xml" : "mcmc.xml").toString());
            }
            default -> throw new IllegalArgumentException("Unknown original stage " + operation);
        }
        return List.copyOf(args);
    }

    private void number(List<String> command, String key, String flag) {
        if (options.containsKey(key)) command.addAll(List.of(flag,options.get(key)));
    }

    private void flag(List<String> command, String key, String flag) {
        if (FollowupSupport.bool(options,key,false)) command.add(flag);
    }

    static String readVersion(String banner) throws IOException {
        var match = VERSION.matcher(banner);
        if (!match.find()) throw new NoSuchFileException("The original version banner did not identify its release");
        return match.group(1);
    }

    private Path binary() throws IOException {
        String release = options.get("release");
        Path installation;
        if (options.containsKey("runtime-dir")) installation = Path.of(options.get("runtime-dir")).toAbsolutePath().normalize();
        else if (System.getenv("FINESTRUCTURE_RUNTIME_DIR") != null)
            installation = Path.of(System.getenv("FINESTRUCTURE_RUNTIME_DIR")).toAbsolutePath().normalize();
        else if (release.equals(FineStructureStandaloneRuntime.PAINTER))
            installation = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","chromopainterv2","8431f656","bin");
        else if (release.equals(FineStructureStandaloneRuntime.COMBINER))
            installation = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","chromocombine","0.0.4","bin");
        else installation = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","finestructure",release,"bin");
        String name = options.get("release").equals("0.0.2") ? "finestructure" : "fs";
        if (release.equals(FineStructureStandaloneRuntime.PAINTER)) name = "ChromoPainterv2";
        if (release.equals(FineStructureStandaloneRuntime.COMBINER)) name = "chromocombine";
        if (System.getProperty("os.name").toLowerCase(Locale.ROOT).contains("win")) name += ".exe";
        for (Path p : List.of(installation.resolve(name),installation.resolve("bin").resolve(name)))
            if (Files.isRegularFile(p) && Files.isExecutable(p)) return p;
        throw new NoSuchFileException("Missing original executable " + name + " under " + installation);
    }

    Map<String,Object> execute(Path stage, Path products, List<String> warnings) throws Exception {
        Path executable = binary();
        String before = FollowupSupport.hash(executable);
        Path banner = stage.resolve("version.log");
        String release = options.get("release");
        boolean standalonePainter = release.equals(FineStructureStandaloneRuntime.PAINTER);
        boolean standalone = standalonePainter || release.equals(FineStructureStandaloneRuntime.COMBINER);
        String versionOption = standalone ? "-h" : release.equals("0.0.2") ? "-V" : "--version";
        int versionExit = process(List.of(executable.toString(),versionOption),stage,banner,30);
        String versionText = Files.readString(banner,StandardCharsets.UTF_8);
        Map<String,String> provenance = Map.of();
        if (standalone) {
            provenance = FineStructureStandaloneRuntime.identity(release,executable,before,versionText,versionExit);
            if (standalonePainter && FollowupSupport.integer(options,"samples",10,0,Integer.MAX_VALUE) > 0)
                warnings.add("The standalone ChromoPainterv2 original seeds its sampled donor paths from the clock. Repeated path draws can differ.");
        } else {
            if (versionExit != 0) throw new NoSuchFileException("Original version command exited " + versionExit + ". Check this installation and its shared libraries");
            String detected = readVersion(versionText);
            if (!release.equals(detected))
                throw new NoSuchFileException("Selected release " + release + " but the installed executable reports " + detected);
        }
        var labels = new ArrayList<String>();
        if (inputs.containsKey("counts")) {
            try (var reader = Files.newBufferedReader(inputs.get("counts"))) {
                labels.addAll(org.jlinalg.genetics.FineStructurePosterior.readCountsLabels(reader));
            }
            if (inputs.containsKey("mcmc")) FineStructureOutputs.partitions(inputs.get("mcmc"),labels);
            if (inputs.containsKey("state")) FineStructureOutputs.partitions(inputs.get("state"),labels);
        }
        if (operation.equals("paint-original")) {
            if (options.containsKey("mutation") && Double.parseDouble(options.get("mutation")) == 0)
                warnings.add("The original treats -M 0 as a request for its Watterson estimate of mutation.");
            if (Files.size(inputs.get("phase")) == 0 || Files.size(inputs.get("ids")) == 0
                    || inputs.containsKey("recomb") && Files.size(inputs.get("recomb")) == 0)
                throw new IOException("Empty PHASE, identifiers, or recombination map");
        }
        List<String> args = arguments(executable,products);
        int seconds = FollowupSupport.integer(options,"timeout-seconds",0,0,Integer.MAX_VALUE);
        Path log = stage.resolve("runtime.log");
        int exit = process(args,products,log,seconds);
        if (exit != 0) throw new IOException("Original fs " + args.get(1) + " exited " + exit);
        boolean upstreamWarning = false;
        try (var lines = new java.io.BufferedReader(new java.io.InputStreamReader(Files.newInputStream(log),StandardCharsets.UTF_8))) {
            for (String line; (line = lines.readLine()) != null;) {
                String message = line.stripLeading().toUpperCase(Locale.ROOT);
                if (message.startsWith("ERROR:") || message.startsWith("FATAL:"))
                    throw new IOException("Original process reported an error in runtime.log");
                if (message.startsWith("WARNING:")) upstreamWarning = true;
            }
        }
        if (upstreamWarning) warnings.add("The original runtime emitted a warning. Inspect its full text in runtime.log.");
        if (!before.equals(FollowupSupport.hash(executable))) throw new IOException("Original executable changed during analysis");
        Map<String,Object> metrics = FineStructureOutputs.validate(operation,products,labels,options,warnings);
        Map<String,Object> report = new LinkedHashMap<>();
        report.put("original_mode",operation.equals("extract-original") ? args.get(4) : operation.substring(0,operation.indexOf('-')));
        report.put("release",release);
        if (!provenance.isEmpty()) report.put("upstream_build",provenance);
        report.put("executable_sha256",before);
        report.put("scientific_outputs",metrics);
        report.put("warnings",warnings);
        return report;
    }

    private static int process(List<String> arguments, Path cwd, Path log, int timeout) throws Exception {
        Process child;
        try {
            child = new ProcessBuilder(arguments).directory(cwd.toFile()).redirectErrorStream(true)
                    .redirectOutput(log.toFile()).start();
        } catch (IOException failure) {
            throw new NoSuchFileException("Unable to launch original fs. Check platform, execute permission and dynamic libraries. " + failure.getMessage());
        }
        try {
            child.getOutputStream().close();
            if (timeout > 0 && !child.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original fs exceeded the requested timeout");
            return child.waitFor();
        } finally {
            if (child.isAlive()) {
                var descendants = OwnedProcesses.descendants(child).toList();
                descendants.forEach(ProcessHandle::destroyForcibly);
                child.destroyForcibly();
                child.waitFor();
                for (ProcessHandle p : descendants) if (p.isAlive()) p.onExit().get(15,TimeUnit.SECONDS);
            }
        }
    }
}
