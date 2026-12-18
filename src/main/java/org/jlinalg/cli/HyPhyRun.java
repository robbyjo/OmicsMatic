/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.jlinalg.cli.FollowupSupport.*;

/** Isolated, single-thread execution of the pinned BUSTED template. */
final class HyPhyRun {
    private HyPhyRun() {}

    private static void pin(Path path,String expected) throws IOException {
        if (!Files.isRegularFile(path) || !Files.isReadable(path))
            throw new NoSuchFileException("Missing pinned runtime file "+path);
        if (!hash(path).equals(expected)) throw new IOException("Runtime checksum mismatch at "+path);
    }

    private static String verify(Path home) throws IOException {
        Path exe=home.resolve("bin/hyphy");
        pin(exe,"4fac8dbf6ee3157eaf8186626aa28d26bb7f52e9937cd3db4db9ee4e5ac53222");
        if (!Files.isExecutable(exe)) throw new AccessDeniedException("Check execute permission on "+exe);
        pin(home.resolve("lib/libcrypto.so.1.1"),"c1d7452fff571a6de4024b6e6e73d9b49c6e0f145e4ff5ec62e9d456670f3773");
        pin(home.resolve("lib/libssl.so.1.1"),"674519c37363e23d2dae1709f5f79b4265239409a274042962f38751c3d95ac2");
        Path library=home.resolve("share/hyphy");
        pin(library.resolve("TemplateBatchFiles/SelectionAnalyses/BUSTED.bf"),
                "255b8d0194b21103c2e4a7d136dfe8523d605c9dcc8779aa0ecfc4fefa714576");
        MessageDigest digest;
        try { digest=MessageDigest.getInstance("SHA-256"); }
        catch (NoSuchAlgorithmException e) { throw new AssertionError(e); }
        try (var paths=Files.walk(library)) {
            for (var p:paths.filter(Files::isRegularFile).sorted(Comparator.comparing(Path::toString)).toList())
                digest.update((home.relativize(p).toString().replace('\\','/')+"\t"+hash(p)+"\n").getBytes(UTF_8));
        }
        String result=HexFormat.of().formatHex(digest.digest());
        if (!result.equals("db96967a3c9b40dfc52f033ec99f8265632e6c977795a1a333c1959b02b0577e"))
            throw new IOException("Use the complete unmodified share/hyphy library from install.py");
        return result;
    }

    private static int execute(List<String> command,Path home,Path dir,Path log,int seconds)
            throws IOException,InterruptedException {
        var proc=new ProcessBuilder(command).directory(dir.toFile())
                .redirectErrorStream(true).redirectOutput(log.toFile());
        proc.environment().put("LD_LIBRARY_PATH",home.resolve("lib").toString());
        proc.environment().put("OMP_NUM_THREADS","1");
        Process run;
        try { run=proc.start(); }
        catch (IOException ex) { throw new AccessDeniedException("Cannot launch HyPhy. Check Linux dependencies and permissions. "+ex.getMessage()); }
        try {
            run.getOutputStream().close();
            if (!run.waitFor(seconds,TimeUnit.SECONDS))
                throw new IOException("HyPhy timed out. Check hyphy.log or increase --timeout-seconds");
            return run.exitValue();
        } finally {
            if (run.isAlive()) run.destroyForcibly().waitFor();
        }
    }

    static Map<String,Long> run(Map<String,String> options,Map<String,Path> inputs,Path stage,
            List<String> warnings,Map<String,Object> manifest) throws IOException,InterruptedException {
        String origin=options.getOrDefault("tree-origin","unspecified");
        if (!Set.of("codon","protein","unspecified").contains(origin))
            throw new IllegalArgumentException("Use --tree-origin protein, codon or unspecified");
        int seconds=integer(options,"timeout-seconds",86400,1,604800);
        int seed=integer(options,"seed",1,1,Integer.MAX_VALUE);
        manifest.put("tree_origin",origin);
        warnings.add("Tree origin ("+origin+") is user declared. P017 Methods use a nucleotide tree and the README uses protein. Check the supplied tree.");
        Path dir=Files.createDirectory(stage.resolve("work"));
        var expected=HyPhyInput.prepare(inputs.get("alignment"),inputs.get("tree"),dir,warnings);
        Path home=Path.of(options.get("runtime")).toAbsolutePath().normalize();
        manifest.put("library_sha256",verify(home));
        Path log=stage.resolve("hyphy.log");
        String exe=home.resolve("bin/hyphy").toString();
        if (execute(List.of(exe,"--version"),home,dir,log,30)!=0)
            throw new NoSuchFileException("HyPhy could not start. Check installed dynamic libraries");
        String version=Files.readString(log).strip();
        if (!version.contains("HYPHY 2.5.14(MP)")) throw new IOException("Expected HyPhy 2.5.14 MP");
        manifest.put("engine",version);
        var command=new ArrayList<>(List.of(exe,"LIBPATH="+home.resolve("share/hyphy"),"CPU=1"));
        if (options.containsKey("seed")) command.add("ENV=SetParameter(RANDOM_SEED,"+seed+",0);");
        command.addAll(List.of("busted","--alignment","input.fa","--tree","tree.nwk","--output","fit.json"));
        manifest.put("argv",command);
        int status=execute(command,home,dir,log,seconds);
        if (status!=0) throw new IOException("BUSTED exited "+status);
        Path fit=dir.resolve("fit.json");
        if (!Files.isRegularFile(fit) || Files.size(fit)==0) throw new IOException("Missing BUSTED fit");
        var metrics=HyPhyResult.write(fit,stage,warnings,expected);
        for (String file:List.of("id-map.tsv","fit.json")) Files.move(dir.resolve(file),stage.resolve(file));
        removeTree(dir);
        return metrics;
    }
}
