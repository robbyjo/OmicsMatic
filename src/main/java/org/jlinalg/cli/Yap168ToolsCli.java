/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Source-bound YAP mapping; original setup/export is always a separate action. */
public final class Yap168ToolsCli {
    private Yap168ToolsCli() { }
    static final String ACTION="Read root WARNINGS.md, FAILURE.json and every numbered original process stdout/stderr ledger. Missing, forbidden or unsupported prerequisites: SKIP3/exit3; skip dependent analysis and use separate permitted setup or supply exact offline files. Analysis never downloads/installs software or enables local WSL. Invalid data, source/runtime integrity, process, numeric or whole-cohort capacity failure: FAIL2/exit2; no completed prefix. Preserve original/captured inputs and all raw, partial and failed outputs; correct the cause and use a NEW output path. Never patch upstream, refresh saved identities, repair read names, subset the declared cohort or silently change scientific parameters. Select the Bowtie1/Bowtie2 source basis explicitly. Input is the complete declared already-demultiplexed cell FASTQ cohort; biological identity, preprocessing, P061 cell QC and whole-paper reproduction are not inferred.";
    public static void main(String[] args){System.exit(run(args,System.out,System.err));}
    static int run(String[] args,PrintStream out,PrintStream err) {
        Path root=null;
        try {
            if(args.length==0||args.length==1&&args[0].equals("--help")) {
                emit(out,"YAP1.6.8 source-bound development mapping:\njava -cp omicsmatic.jar org.jlinalg.cli.Yap168ToolsCli --request JSON --out NEW_DIRECTORY\n--example\n--export-setup NEW_DIRECTORY\n\nFull execution qualification and catalog admission must be checked separately.\n\n"+ACTION);return out.checkError()?2:0;
            }
            if(args.length==1&&args[0].equals("--example")){out.write(Yap168Runtime.asset("mapping-request-example.json"));return out.checkError()?2:0;}
            if(args.length==2&&args[0].equals("--export-setup")){root=newDirectory(Path.of(args[1]));export(root);emit(out,"Original separate setup exported; no installation or analysis: "+root);return out.checkError()?2:0;}
            if(args.length!=4||!args[0].equals("--request")||!args[2].equals("--out"))throw new IOException("Require --request JSON --out NEW_DIRECTORY, --example or separate --export-setup NEW_DIRECTORY");
            Path candidate=Path.of(args[3]).toAbsolutePath().normalize();if(Files.exists(candidate,LinkOption.NOFOLLOW_LINKS))throw new IOException("Output already exists; preserve it and select a NEW directory");
            BismarkRuntime.requireLinux();root=newDirectory(candidate);Yap168Workflow.execute(Path.of(args[1]).toAbsolutePath().normalize(),root,()->{});
            emit(out,"Complete declared YAP mapping cohort passed: "+root+"\n"+ACTION);return out.checkError()?2:0;
        }catch(Exception|LinkageError failure) {
            int code=failure instanceof NextflowProcess.Unavailable?3:2;
            if(root!=null)try{writeJson(root.resolve("FAILURE.json"),Map.of("status",code==3?"SKIP3":"FAIL2","cause",failure.toString(),"required_action",ACTION,"complete_cohort",false));Files.writeString(root.resolve("WARNINGS.md"),(code==3?"\nSKIP3 - DEPENDENT ANALYSIS SKIPPED\n":"\nFAIL2 - NO COMPLETE COHORT\n")+failure+"\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE,StandardOpenOption.APPEND);}catch(Exception reporting){failure.addSuppressed(reporting);}
            emit(err,(code==3?"SKIP3 - DEPENDENT ANALYSIS SKIPPED: ":"FAIL2 - NO COMPLETE COHORT: ")+failure+"\n"+ACTION);return code;
        }
    }
    private static void emit(PrintStream stream,String text){stream.writeBytes((text+"\n").getBytes(StandardCharsets.UTF_8));}
    private static Path newDirectory(Path value)throws IOException {
        Path path=value.toAbsolutePath().normalize();if(path.getParent()==null||!path.getParent().toRealPath().equals(path.getParent()))throw new IOException("Require NEW output with existing canonical parent");
        return path.getFileSystem().supportedFileAttributeViews().contains("posix")?Files.createDirectory(path,java.nio.file.attribute.PosixFilePermissions.asFileAttribute(java.nio.file.attribute.PosixFilePermissions.fromString("rwx------"))):Files.createDirectory(path);
    }
    static byte[] splitAsset(String name)throws IOException {
        try(var stream=Yap168ToolsCli.class.getResourceAsStream("/org/jlinalg/omics/yap168/"+name)){if(stream==null)throw new IOException("Missing packaged YAP source asset");return stream.readAllBytes();}
    }
    private static void export(Path root)throws IOException {
        BismarkToolsCli.exportSetup(Files.createDirectory(root.resolve("bismark")));Path split=Files.createDirectory(root.resolve("yap168")),runtime=Files.createDirectory(root.resolve("yap168-runtime"));
        for(String name:List.of("PROFILES.json","LICENSE-CEMBA-DATA.txt","NOTICE.txt"))Files.write(split.resolve(name),splitAsset(name),StandardOpenOption.CREATE_NEW);
        for(String name:List.of("PROFILES.json","prepare_runtime.py","original_contacts.py","mapping-request-example.json"))Files.write(runtime.resolve(name),Yap168Runtime.asset(name),StandardOpenOption.CREATE_NEW);
        Path licences=Files.createDirectory(runtime.resolve("licences"));for(String name:List.of("allcools","bedtools","cutadapt","dnaio","picard","xopen"))Files.write(licences.resolve(name+"-LICENSE.txt"),Yap168Runtime.asset("licences/"+name+"-LICENSE.txt"),StandardOpenOption.CREATE_NEW);
        Files.writeString(root.resolve("SETUP.txt"),"SEPARATE ORIGINAL YAP/BISMARK SETUP ONLY\n\nUse authorized Linux x86_64 CPython3.8.18 and Java17 or newer. Keep local WSL disabled.\npython -B yap168-runtime/prepare_runtime.py --out /private/NEW_yap_runtime --allow-download\npython -B bismark/prepare_runtime.py --bismark 0.20.1 --aligner bowtie2-2.3.0 --out /private/NEW_bismark_runtime --allow-download\nFor DEPOSITED_TEMPLATE two-pass mode explicitly select --aligner bowtie-1.3.1 instead. METHODS_BOWTIE2 is a separately declared source basis.\n\nUse --offline-directory instead of --allow-download where required. YAP filenames/pins are in its profiles and referenced source profiles; SAMtools archive filename is samtools-1.9.tar.bz2. The separate Bismark installer uses <package-key>.archive filenames. No user analysis or installation was performed by export.\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        writeJson(root.resolve("EXPORT.json"),Map.of("status","EXPORTED_SEPARATE_YAP168_ORIGINAL_SETUP","installation_performed",false,"analysis_performed",false,"files",manifest(tree(root,1000,10000000,10000000,()->{}))));
    }
}
