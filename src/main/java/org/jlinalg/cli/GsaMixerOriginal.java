/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.concurrent.TimeUnit;
import java.util.zip.GZIPInputStream;

final class GsaMixerOriginal {
    private GsaMixerOriginal() {}
    static final String COMMIT = "ab28c098d5394b1c95c0f3494915da4e825e0d3e";
    private static final Map<String,String> SOURCES = Map.of(
            "mixer.py","2e8f69f5d37bacc2a8c41a3ebfa0571494a7f8e2be424fcb237ed1686129b46f",
            "version.py","0e261c9a201b1adf07c58539dc5aa419f9e226d9c5bb46ca4808d0592431a3ed",
            "mixer/cli.py","801a12779e48b5e3c8fd49f02c334f5389a794b007898892e92f01777d410746",
            "mixer/libbgmg.py","2613ab45c69f69bcad06f90a7694555f4de0875c38193df75491b56cd672a81d",
            "mixer/utils.py","79e86f6c92f933fdc24e7111056120f1f47d109d591095cb59442ad9d1c5d254",
            "mixer/utils_obsolete.py","4c401ac8b29166edf58664db49a24f0b9bdb4f4c66017ec8e543e1d80e097968");

    static void run(String op, Map<String,String> opts, Path stage, Map<String,Object> details, List<String> warnings) throws Exception {
        Path defaultRoot = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","gsa-mixer","2.1.1");
        Path root = Path.of(opts.getOrDefault("runtime-dir",defaultRoot.toString())).toAbsolutePath().normalize();
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        details.put("gsa_mixer_version","2.1.1");
        details.put("source_commit",COMMIT);
        if (op.equals("magma")) {
            magma(opts,stage,root,timeout,details,warnings);
            return;
        }
        var plan = GsaMixerOriginalInputs.plan(op,opts,details);
        if (op.equals("baseline") || op.equals("full")) {
            if (plan.chromosomes().size()<22) warnings.add("The fit covers chromosomes "+plan.chromosomes()+". Interpret heritability and enrichment within this reference subset.");
            if (opts.containsKey("adam-epoch")) warnings.add("This fit used a user-selected ADAM optimization schedule. Short tutorial schedules demonstrate the workflow. Review stability with the original full schedule before interpreting effect sizes.");
            if (op.equals("full") && "0".equals(opts.get("se-samples"))) warnings.add("No uncertainty samples were requested. Gene-set standard errors from this run are undefined.");
        }
        Path driver = MixerOriginalInputs.regular(Path.of(opts.getOrDefault("mixer-py",root.resolve("precimed/mixer.py").toString())));
        for (var expected : SOURCES.entrySet()) {
            Path p = expected.getKey().equals("mixer.py") ? driver : driver.getParent().resolve(expected.getKey());
            if (!FollowupSupport.hash(MixerOriginalInputs.regular(p)).equals(expected.getValue()))
                throw new NoSuchFileException("Incompatible GSA-MiXeR source at " + p + ". Install release 2.1.1 (" + COMMIT + ")");
        }
        String python = FollowupSupport.executable(opts.getOrDefault("python",root.resolve("bin/python").toString()));
        var command = new ArrayList<>(List.of(python,driver.toString()));
        command.addAll(plan.arguments());
        details.put("source_sha256",SOURCES);
        if (!op.equals("split")) {
            Path lib = MixerOriginalInputs.regular(Path.of(opts.getOrDefault("lib",root.resolve("lib/libbgmg.so").toString())));
            String libHash=FollowupSupport.hash(lib);
            details.put("libbgmg_sha256",libHash);
            if (!libHash.equals("e53719b3ef26ea82f5a65a19a4545002d806a362f16f3b3b71986caba09411b3"))
                warnings.add("The shared library differs from the original Linux release image. Verify that this platform build uses the pinned 2.1.1 source before using its results.");
            command.addAll(List.of("--lib",lib.toString()));
        }
        Files.createDirectory(stage.resolve("original"));
        invoke(command,stage,"runtime",timeout,details,warnings);
        scan(stage.resolve("original/model.log"),warnings);
        GsaMixerOriginalResults.publish(op,stage,plan.chromosomes(),opts,details,warnings);
    }

    private static void magma(Map<String,String> opts, Path stage, Path root, int timeout, Map<String,Object> details,
                              List<String> warnings) throws Exception {
        var hashes = new LinkedHashMap<String,String>();
        details.put("input_sha256",hashes);
        Path trait = Path.of(GsaMixerOriginalInputs.input(opts,"trait1-file",List.of(),hashes));
        String genes = GsaMixerOriginalInputs.input(opts,"gene-loc",List.of(),hashes);
        String sets = GsaMixerOriginalInputs.input(opts,"set-annot",List.of(),hashes);
        String bfile = Path.of(FollowupSupport.required(opts,"bfile")).toAbsolutePath().normalize().toString();
        for (String suffix : List.of(".bed",".bim",".fam")) MixerOriginalInputs.hashInput(Path.of(bfile+suffix),hashes);
        String snp=opts.getOrDefault("snp-column","SNP"), p=opts.getOrDefault("p-column","P"), n=opts.getOrDefault("n-column","N");
        for (String name : List.of(snp,p,n)) if (!name.matches("[A-Za-z0-9_.-]+")) throw new IOException("Invalid MAGMA summary column " + name);
        if (List.of(snp,p,n).stream().distinct().count() != 3) throw new IOException("SNP, P and N columns must be distinct");
        try (var reader = FollowupSupport.textReader(trait)) {
            String header=reader.readLine();
            if (header==null || !List.of(header.strip().split("\\s+")).containsAll(List.of(snp,p,n)))
                throw new IOException("GWAS header lacks the selected MAGMA columns " + List.of(snp,p,n));
        }
        int window = FollowupSupport.integer(opts,"window-kb",10,0,Integer.MAX_VALUE);
        String executable = FollowupSupport.executable(opts.getOrDefault("magma",root.resolve("bin/magma").toString()));
        if (Files.isRegularFile(Path.of(executable))) details.put("magma_sha256",FollowupSupport.hash(Path.of(executable)));
        invoke(List.of(executable,"--version"),stage,"magma-version",timeout,details,warnings);
        String version = Files.readString(stage.resolve("magma-version.log")).strip();
        if (!version.matches("(?s).*MAGMA version:\\s*v1\\.10(?:\\s.*)?"))
            throw new NoSuchFileException("Expected MAGMA v1.10. Select the study release with --magma. Found " + version);
        details.put("magma_version",version);
        Files.createDirectory(stage.resolve("original"));
        Path plain = stage.resolve("unpacked.sumstats");
        try {
            if (trait.toString().endsWith(".gz")) {
                try (var input = new GZIPInputStream(Files.newInputStream(trait))) { Files.copy(input,plain); }
                trait = plain;
            }
            invoke(List.of(executable,"--snp-loc",bfile+".bim","--gene-loc",genes,"--out","original/magma.step1",
                    "--annotate","window="+window),stage,"magma-annotate",timeout,details,warnings);
            requireProduct(stage.resolve("original/magma.step1.genes.annot"));
            invoke(List.of(executable,"--pval",trait.toString(),"snp-id="+snp,"pval="+p,"ncol="+n,"--bfile",bfile,
                    "--gene-annot","original/magma.step1.genes.annot","--out","original/magma.step2"),stage,"magma-genes",timeout,details,warnings);
            requireProduct(stage.resolve("original/magma.step2.genes.raw"));
            requireProduct(stage.resolve("original/magma.step2.genes.out"));
            invoke(List.of(executable,"--gene-results","original/magma.step2.genes.raw","--set-annot",sets,"--out","original/magma"),
                    stage,"magma-sets",timeout,details,warnings);
            GsaMixerOriginalResults.magma(stage,details);
        } finally { Files.deleteIfExists(plain); }
    }

    static void requireProduct(Path file) throws IOException {
        if (!Files.isRegularFile(file) || Files.size(file)==0) throw new IOException("Missing or empty original product " + file.getFileName());
    }

    private static void invoke(List<String> cmd, Path stage, String name, int timeout, Map<String,Object> details, List<String> warnings) throws Exception {
        Path log=stage.resolve(name+".log");
        details.put(name+"_command",cmd);
        var builder=new ProcessBuilder(cmd).directory(stage.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("PYTHONDONTWRITEBYTECODE","1");
        builder.environment().remove("BGMG_SHARED_LIBRARY");
        Process process;
        try { process=builder.start(); }
        catch (IOException e) { throw new NoSuchFileException("Cannot launch " + cmd.get(0) + ". Select a working --python, --magma or --runtime-dir. " + e.getMessage()); }
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException(name+" exceeded --timeout-seconds="+timeout);
            int code=process.exitValue();
            details.put(name+"_exit",code);
            String tail=scan(log,warnings);
            if (code!=0) {
                String s=tail.toLowerCase(Locale.ROOT);
                if (s.contains("modulenotfounderror") || s.contains("importerror:") || s.contains("failed to load bgmg shared library") ||
                        s.contains("cannot open shared object file") || s.contains("undefined symbol:") || s.contains("wrong elf class"))
                    throw new NoSuchFileException("The original release's dependencies could not load. Restore its matching Python environment and compiled libbgmg. " + tail);
                throw new IOException(name+" exited "+code+". "+tail);
            }
        } finally {
            if (process.isAlive()) {
                var descendants=OwnedProcesses.descendants(process).toList();
                descendants.forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().waitFor();
                for (var child : descendants) if (child.isAlive()) child.onExit().get(10,TimeUnit.SECONDS);
            }
        }
    }

    private static String scan(Path log, List<String> warnings) throws IOException {
        if (!Files.isRegularFile(log)) return "";
        var tail=new ArrayDeque<String>();
        int count=0;
        String first="";
        try (var reader=Files.newBufferedReader(log)) {
            for (String line; (line=reader.readLine())!=null;) {
                if (line.isBlank()) continue;
                String trimmed=line.length()>400 ? line.substring(0,400) : line;
                if (tail.size()==6) tail.removeFirst();
                tail.addLast(trimmed);
                if (line.toLowerCase(Locale.ROOT).contains("warning")) {
                    if (count++ == 0) first=trimmed;
                }
            }
        }
        if (count>0) warnings.add("The original program reported "+count+" warning lines in "+log.getFileName()+". First warning: "+first+
                ". Check affected genes, reference coverage and numerical uncertainty before interpreting the results.");
        return String.join(" | ",tail);
    }
}
