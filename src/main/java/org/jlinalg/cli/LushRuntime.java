/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Private Bgi-LUSH distribution, no shell and no library search through the caller's environment. */
final class LushRuntime {
    private LushRuntime() {}
    static final String REVISION = "d282df8b0d6207a1e268cf115216520fe9ab0c87";
    private static final Map<String,String> FILES = Map.ofEntries(
        Map.entry("bin/LUSH_toolkit-GenotypeGVCFs/libread_bam.so", "7d20b33bd4a2d4f9a6f489ff8bccc72dc25a977cb57881dc3f26a87d9074ca73"),
        Map.entry("bin/LUSH_toolkit-GenotypeGVCFs/lush_genotypegvcfs", "6b2c8e813404f7c4bf9d0ccef1b8f1eced07b59f190b41609025a8964d51bac7"),
        Map.entry("bin/LUSH_toolkit-HC/libIOStream.so", "99bff47e2cc8bb4c81821db89028752c3482dc90134dba6ad8dde4c6cac17bb0"),
        Map.entry("bin/LUSH_toolkit-HC/libassemble.so", "70740dd2561e1b499080eb8c2536cdb9f8248f8084823b18526c2a24931e154f"),
        Map.entry("bin/LUSH_toolkit-HC/libbase.so", "5edc6433d596720719226ea64d317b575386763595716949990ccfa16893b5de"),
        Map.entry("bin/LUSH_toolkit-HC/libboost_program_options.so.1.69.0", "cb7743a99324cb1b85cad7d4ccae96cc063089eae27720d37d778bf2942f1b70"),
        Map.entry("bin/LUSH_toolkit-HC/libdeflate.so.0", "cffed009df46392f2ef4fe8c19ec3c3c1c3f28b60f249b0147543bd95abba693"),
        Map.entry("bin/LUSH_toolkit-HC/libgenotype.so", "dd788e1528b82551e0536290d4852a1d521c336941456fd0f6388b6f387f9741"),
        Map.entry("bin/LUSH_toolkit-HC/libhaplotypecaller.so", "dd27848fa23f318125641a9a9f1ef9f7e7b6a7595dc813ed074037f979983af8"),
        Map.entry("bin/LUSH_toolkit-HC/libhts.so.3", "29521232e1b8da87ef2f3ddbd5340731477706ae532162f5fa57867d2b8ccb86"),
        Map.entry("bin/LUSH_toolkit-HC/liblogger.so", "d204b756b6a9e4a6d318caf6ca4455089d72f7507cc48926e76cd9010c424944"),
        Map.entry("bin/LUSH_toolkit-HC/libpairhmm.so", "a2e279cf771724d2629e2bdb4ffc0dda2f90cba1b16771a0d272d886cf8beaf3"),
        Map.entry("bin/LUSH_toolkit-HC/libregion.so", "a006064856c97e1ffe5d5c2f5738483369a82ae2b5f6ed2da0aa7a029f40ff0a"),
        Map.entry("bin/LUSH_toolkit-HC/libutils.so", "2e814e5046ab5ce1258ac138656812456f67a83e7b11e2381c6c0e9c069f14a6"),
        Map.entry("bin/LUSH_toolkit-HC/libwriter.so", "a5596b56d0e0e3c93327e4d13b4353ba2a6ec56e70007176108d27add86a761f"),
        Map.entry("bin/LUSH_toolkit-HC/lush_hc", "f7813d9c59396d774062a8f58030290cccce4a2a05203f80add19d52592ef012"),
        Map.entry("bin/version", "32f81e1c80ff40bf80dc874acc9a173e6caa2658b82a3c381b87bdb46628787a"),
        Map.entry("license", "0a9f3184bb566bc3998167fece4e06d501c582743c9ec0cd78603306d7d52bda")
    );

    static Path verify(String directory, boolean call) throws IOException {
        if (directory == null || directory.isBlank() || !System.getProperty("os.name").equals("Linux")
                || !Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))
            throw new NoSuchFileException("Provide the pinned private --runtime on Linux x86-64");
        Path root = Path.of(directory).toRealPath();
        if (root.toString().matches("(?s).*[:;$\\p{Cntrl}].*"))
            throw new IOException("Move the private runtime to a simple directory path");
        String prefix = "bin/LUSH_toolkit-"+(call?"HC":"GenotypeGVCFs")+"/";
        Path dir = root.resolve(prefix);
        if (!Files.isDirectory(dir)) throw new NoSuchFileException("Missing "+prefix);
        if (!dir.toRealPath().equals(dir)) throw new IOException("Use an unlinked private runtime tree");
        try (var entries = Files.list(dir)) {
            for (Path p : entries.toList())
                if (!FILES.containsKey(prefix+p.getFileName())) throw new IOException("Unexpected file in "+prefix);
        }
        for (var pin : FILES.entrySet()) {
            String name = pin.getKey();
            if (name.startsWith("bin/LUSH_toolkit-") && !name.startsWith(prefix)) continue;
            Path file = root.resolve(name);
            if (!Files.isRegularFile(file) || !Files.isReadable(file)) throw new NoSuchFileException("Missing "+name);
            if (Files.isSymbolicLink(file) || !FollowupSupport.hash(file).equals(pin.getValue()))
                throw new IOException("Runtime checksum or link mismatch. Restore "+name+" from "+REVISION);
        }
        Path exe = dir.resolve(call?"lush_hc":"lush_genotypegvcfs");
        if (!Files.isExecutable(exe)) throw new AccessDeniedException("Enable execution for "+exe.getFileName());
        return exe;
    }

    static long execute(boolean call, Path exe, Map<String,Path> inputs, int threads, int timeout,
                        Path work, Path output, Path log, List<String> warnings) throws IOException, InterruptedException {
        String name = call ? "calls.g.vcf.gz" : "genotypes.vcf.gz";
        String sample;
        Map<String,Integer> contigs;
        List<String> command;
        if (call) {
            Path index = inputs.get("bam-index");
            sample = PbsvInput.validate(inputs.get("bam"),index,inputs.get("reference"),inputs.get("fai"),null);
            contigs = new LinkedHashMap<>();
            for (String line : Files.readAllLines(inputs.get("fai"))) {
                String[] f = line.split("\t");
                contigs.put(f[0],Integer.parseInt(f[1]));
            }
            String ext;
            try (InputStream stream = Files.newInputStream(index)) {
                ext = Arrays.equals(stream.readNBytes(4),new byte[]{'B','A','I',1})?".bai":".csi";
            }
            Files.createSymbolicLink(work.resolve("input.bam"),inputs.get("bam").toRealPath());
            Files.createSymbolicLink(work.resolve("input.bam"+ext),index.toRealPath());
            Files.createSymbolicLink(work.resolve("input.fa"),inputs.get("reference").toRealPath());
            Files.createSymbolicLink(work.resolve("input.fa.fai"),inputs.get("fai").toRealPath());
            command = List.of(exe.toString(),"HaplotypeCaller","--nthreads",Integer.toString(threads),
                    "-R","input.fa","-I","input.bam","--pcr-indel-model","NONE",
                    "--base-quality-score-threshold","20","--emit-ref-confidence","GVCF","-O",name);
        } else {
            var info = LushCalls.read(inputs.get("gvcf"),true);
            sample = info.sample();
            contigs = info.contigs();
            Files.createSymbolicLink(work.resolve("input.g.vcf.gz"),inputs.get("gvcf").toRealPath());
            command = List.of(exe.toString(),"input.g.vcf.gz",name,"10");
        }
        var builder = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                .redirectInput(new File("/dev/null")).redirectOutput(log.toFile());
        var env = builder.environment();
        env.clear();
        env.put("PATH","/usr/bin:/bin");
        env.put("LC_ALL","C");
        env.put("OMP_NUM_THREADS",Integer.toString(threads));
        env.put("LD_LIBRARY_PATH",exe.getParent().toString());
        Process p = builder.start();
        try {
            if (!p.waitFor(timeout,TimeUnit.SECONDS))
                throw new IOException("LUSH timeout. Check resources and --timeout");
        } finally {
            if (p.isAlive()) p.destroyForcibly().waitFor();
        }
        boolean version=false, done=false, threshold=!call, model=!call;
        try (var reader = Files.newBufferedReader(log)) {
            for (String line; (line=reader.readLine()) != null;) {
                if (line.contains("error while loading shared libraries"))
                    throw new NoSuchFileException("Restore the missing Linux library listed in runtime.log");
                version |= call ? line.matches("\\s*version\\s*=\\s*2\\.2\\.0\\s*")
                        : line.contains("LUSH_toolkit-GenotypeGVCFs-V1.1.0");
                threshold |= line.matches("\\s*base-quality-score-threshold\\s*=\\s*20\\s*");
                model |= line.matches("\\s*pcr-indel-model\\s*=\\s*NONE\\s*");
                done |= call ? line.contains("Lush-HaplotypeCaller finished.") : line.trim().equals("finish!");
            }
        }
        if (p.exitValue()!=0 || !version || !threshold || !model || !done)
            throw new IOException("Incomplete LUSH run or wrong version/settings. Exit "+p.exitValue()+". Inspect runtime.log");
        var result = LushCalls.read(work.resolve(name),call);
        if (!contigs.equals(result.contigs())) throw new IOException("Output contigs differ from input");
        if (!call && result.sample().equals("GENOTYPES"))
            warnings.add("WARNING. Upstream used GENOTYPES as the output name. Check sample.tsv before combining files.");
        else if (!result.sample().equals(sample)) throw new IOException("Unexpected sample name change");
        Files.writeString(output.resolve("sample.tsv"),"input_sample\toutput_sample\n"+sample+"\t"+result.sample()+"\n");
        Files.move(work.resolve(name),output.resolve(name));
        return result.rows();
    }
}
