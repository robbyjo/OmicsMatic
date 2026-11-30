/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Original GLIMPSE cohort runner; runtime preparation is a separate explicit action. */
public final class GlimpseToolsCli {
    private GlimpseToolsCli() { }
    static final String ACTION="Read WARNINGS.md, FAILURE.json and every original process log. SKIP3/exit3: a prerequisite is missing, forbidden or unsupported; skip dependent analysis and supply the exact permitted Linux x86_64 AVX2 runtime or pinned offline files using separate setup. Keep local WSL disabled. FAIL2/exit2: invalid data, integrity, capacity, numerical or process failure; no completed task prefix is admitted. Preserve original inputs and partial outputs, diagnose the specific cause and retry in a NEW output directory. Do not refresh bindings, rename samples/contigs, repair alleles/counts, normalize probabilities, drop inputs or substitute editions. Scientific options and assembly labels are explicit caller declarations. Original stage outputs and source warnings remain available; a zero process exit, imputed call or no-read outcome does not establish biological accuracy or absence. No runtime, reference data or package is installed/downloaded during analysis.";
    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }
    static int run(String[] args,PrintStream out,PrintStream err) {
        Path owned=null;
        try {
            if(args.length==0||args.length==1&&args[0].equals("--help")) {
                emit(out,"GLIMPSE cohort workflow under development:\njava -cp omicsmatic.jar org.jlinalg.cli.GlimpseToolsCli --request REQUEST.json --out NEW_DIRECTORY\njava -cp omicsmatic.jar org.jlinalg.cli.GlimpseToolsCli --export-setup NEW_DIRECTORY\n"+ACTION);return out.checkError()?2:0;
            }
            if(args.length==2&&args[0].equals("--export-setup")) {
                owned=create(Path.of(args[1]));export(owned);emit(out,"GLIMPSE setup and example requests exported; no installation or analysis: "+owned);return out.checkError()?2:0;
            }
            var options=new HashMap<String,String>();
            for(int i=0;i<args.length;i+=2)if(i+1>=args.length||!Set.of("--request","--out").contains(args[i])||options.putIfAbsent(args[i],args[i+1])!=null)
                throw new IOException("Require unique --request and --out option/value pairs");
            if(!options.keySet().equals(Set.of("--request","--out")))throw new IOException("Require --request and NEW --out");
            owned=create(Path.of(options.get("--out")));Files.writeString(owned.resolve("WARNINGS.md"),"INCOMPLETE - NO COMPLETED GLIMPSE COHORT\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
            var warnings=GlimpseWorkflow.execute(Path.of(options.get("--request")).toAbsolutePath().normalize(),owned,()->{});
            if(!warnings.isEmpty())emit(out,"WARNING: "+warnings.size()+" findings require review before scientific use. Read "+owned.resolve("WARNINGS.md"));
            emit(out,"Complete declared original GLIMPSE cohort passed: "+owned+"\n"+ACTION);return out.checkError()?2:0;
        } catch(Exception|LinkageError failure) {
            int code=failure instanceof NextflowProcess.Unavailable?3:2;var causes=new ArrayList<String>();var seen=Collections.newSetFromMap(new IdentityHashMap<Throwable,Boolean>());
            for(Throwable cause=failure;cause!=null&&seen.add(cause)&&causes.size()<32;cause=cause.getCause())causes.add(cause.toString());String detail=String.join("; caused by: ",causes);
            if(owned!=null)try {
                writeJson(owned.resolve("FAILURE.json"),Map.of("status",code==3?"SKIP3":"FAIL2","cause",failure.toString(),"cause_chain",causes,"required_action",ACTION,"complete_cohort",false));
                Files.writeString(owned.resolve("WARNINGS.md"),(code==3?"SKIP3 - DEPENDENT ANALYSIS SKIPPED: ":"FAIL2 - NO COMPLETE RESULT: ")+detail+"\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE,StandardOpenOption.APPEND);
            } catch(IOException reporting) { failure.addSuppressed(reporting);emit(err,"FAILURE REPORT COULD NOT BE WRITTEN: "+reporting); }
            emit(err,(code==3?"SKIP3 - DEPENDENT ANALYSIS SKIPPED: ":"FAIL2 - NO COMPLETE RESULT: ")+detail+"\n"+ACTION);return code;
        }
    }
    private static void emit(PrintStream stream,String text) { stream.writeBytes((text+"\n").getBytes(StandardCharsets.UTF_8)); }
    private static Path create(Path path)throws IOException {
        path=path.toAbsolutePath().normalize();if(path.getParent()==null||!path.getParent().toRealPath().equals(path.getParent()))throw new IOException("Require NEW output with an existing canonical parent");
        return path.getFileSystem().supportedFileAttributeViews().contains("posix")?Files.createDirectory(path,java.nio.file.attribute.PosixFilePermissions.asFileAttribute(java.nio.file.attribute.PosixFilePermissions.fromString("rwx------"))):Files.createDirectory(path);
    }
    private static void export(Path root)throws IOException {
        var manifest=new TreeMap<String,Object>();
        for(String name:List.of("PROFILES.json","prepare_runtime.py","LICENSE-GLIMPSE-1.1.1.txt","LICENSE-GLIMPSE-2.0.1.txt","request-1.1.1-example.json","request-2.0.1-example.json")) {
            byte[] raw=GlimpseRuntime.asset(name);Files.write(root.resolve(name),raw,StandardOpenOption.CREATE_NEW);manifest.put(name,Map.of("bytes",raw.length,"sha256",sha(raw)));
        }
        Files.writeString(root.resolve("SETUP.txt"),"Separate prerequisite preparation only; no installation or analysis was run.\n\nOn an authorized Linux x86_64 AVX2 host:\npython3 -B prepare_runtime.py --edition 1.1.1 --out /private/NEW_RUNTIME --allow-download\n\nChoose2.0.1 explicitly for that edition. Offline: replace --allow-download with --offline-files /exact/original/files. Supply all selected complete files and hashes in PROFILES.json. Edit every request path, complete cohort, scientific option, build label and resource bound before analysis. GLIMPSE1 consumes prepared original PL/GL; genotype-likelihood calling is a separate declared workflow. GLIMPSE2 READS accepts complete BAM/CRAM cohorts with explicit sample IDs/ploidies and read filters.\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        writeJson(root.resolve("EXPORT.json"),Map.of("status","EXPORTED_GLIMPSE_SETUP_ONLY","installation_performed",false,"analysis_performed",false,"files",manifest));
    }
}
