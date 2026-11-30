/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Original upstream read-backed phasing/tagging with complete native contracts. */
public final class WhatsHapToolsCli {
    private WhatsHapToolsCli() { }
    static final String ACTION = "Read WARNINGS.md, FAILURE.json and every process stdout/stderr. SKIP3/exit3: prerequisite missing, forbidden or unqualified; skip dependent analysis and prepare the exact permitted Linux x86_64 CPython3.11.11 runtime separately, with allowed downloads or pinned offline archives. Keep local WSL disabled. FAIL2/exit2: invalid data, integrity, process or capacity failure; no completed task prefix is admitted. Preserve original inputs and partial outputs, diagnose the specific error, and retry in a NEW output path. Do not patch packages, refresh old binding hashes, rename sample/read/contig IDs, drop inputs or silently change scientific settings. The modes retain every declared VCF sample and alignment file under trusted-GT phasing; no sample/region selection, pedigree inference or genotype-changing mode is applied. Explicit ignore-read-groups and no-reference assumptions require careful interpretation. Zero results do not establish biological absence or phase accuracy. Host standard library, loader and shared libraries are trusted prerequisites; integrity hashes do not authenticate execution history.";
    public static void main(String[] args) { System.exit(run(args, System.out, System.err)); }
    static int run(String[] args, PrintStream out, PrintStream err) {
        Path owned = null;
        try {
            if (args.length == 0 || args.length == 1 && args[0].equals("--help")) {
                emit(out, "WhatsHap development workflows:\njava -cp omicsmatic.jar org.jlinalg.cli.WhatsHapToolsCli --request REQUEST.json --out NEW_DIRECTORY\njava -cp omicsmatic.jar org.jlinalg.cli.WhatsHapToolsCli --export-setup NEW_DIRECTORY\n" + ACTION); return out.checkError() ? 2 : 0;
            }
            if (args.length == 2 && args[0].equals("--export-setup")) {
                owned = create(Path.of(args[1])); export(owned); emit(out, "Setup exported; no installation or analysis: " + owned); return out.checkError() ? 2 : 0;
            }
            var options = new HashMap<String,String>();
            for (int i=0;i<args.length;i+=2)
                if (i+1>=args.length || !Set.of("--request","--out").contains(args[i]) || options.putIfAbsent(args[i],args[i+1])!=null)
                    throw new IOException("Require unique --request and --out option/value pairs");
            if (!options.keySet().equals(Set.of("--request","--out"))) throw new IOException("Require --request and NEW --out");
            owned=create(Path.of(options.get("--out")));
            Files.writeString(owned.resolve("WARNINGS.md"),"INCOMPLETE - NO COMPLETED COHORT\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
            var warnings=WhatsHapWorkflow.execute(Path.of(options.get("--request")).toAbsolutePath().normalize(),owned,()->{});
            if(!warnings.isEmpty())emit(out,"WARNING: "+warnings.size()+" findings require interpretation. Read "+owned.resolve("WARNINGS.md")+" before using results.");
            emit(out,"Complete declared original WhatsHap cohort passed: "+owned+"\n"+ACTION);return out.checkError()?2:0;
        } catch (Exception|LinkageError failure) {
            int code=failure instanceof NextflowProcess.Unavailable?3:2;
            var causes=new ArrayList<String>();var seen=Collections.newSetFromMap(new IdentityHashMap<Throwable,Boolean>());
            for(Throwable cause=failure;cause!=null&&seen.add(cause)&&causes.size()<32;cause=cause.getCause())causes.add(cause.toString());
            String detail=String.join("; caused by: ",causes);
            if(owned!=null)try {
                writeJson(owned.resolve("FAILURE.json"),Map.of("status",code==3?"SKIP3":"FAIL2","cause",failure.toString(),"cause_chain",causes,"required_action",ACTION,"complete_cohort",false));
                Files.writeString(owned.resolve("WARNINGS.md"),(code==3?"SKIP3 - DEPENDENT ANALYSIS SKIPPED: ":"FAIL2 - NO COMPLETE RESULT: ")+detail+"\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE,StandardOpenOption.APPEND);
            } catch(IOException diagnostic) { failure.addSuppressed(diagnostic);emit(err,"FAILURE REPORT COULD NOT BE WRITTEN: "+diagnostic); }
            emit(err,(code==3?"SKIP3 - DEPENDENT ANALYSIS SKIPPED: ":"FAIL2 - NO COMPLETE RESULT: ")+detail+"\n"+ACTION);return code;
        }
    }
    private static void emit(PrintStream stream,String text){stream.writeBytes((text+"\n").getBytes(StandardCharsets.UTF_8));}
    private static Path create(Path path)throws IOException {
        path=path.toAbsolutePath().normalize();if(path.getParent()==null||!path.getParent().toRealPath().equals(path.getParent()))throw new IOException("Require NEW output and an existing canonical parent");
        return path.getFileSystem().supportedFileAttributeViews().contains("posix")?Files.createDirectory(path,java.nio.file.attribute.PosixFilePermissions.asFileAttribute(java.nio.file.attribute.PosixFilePermissions.fromString("rwx------"))):Files.createDirectory(path);
    }
    private static void export(Path root)throws IOException {
        var manifest=new TreeMap<String,Object>();
        for(String name:List.of("PROFILES.json","prepare_runtime.py","workflow_transport.py","request-example.json","LICENSE-WhatsHap.txt")) {
            byte[] bytes=WhatsHapRuntime.asset(name);Files.write(root.resolve(name),bytes,StandardOpenOption.CREATE_NEW);manifest.put(name,Map.of("bytes",bytes.length,"sha256",sha(bytes)));
        }
        Files.writeString(root.resolve("SETUP.txt"),"Separate prerequisites only; this export installs nothing and runs no analysis.\n\nUse a permitted Linux x86_64 host running CPython3.11.11. Keep local WSL disabled.\n\nWith downloads/install allowed:\npython3 -B prepare_runtime.py --edition 2.4 --out /private/NEW_RUNTIME --allow-download\n\nOffline: replace --allow-download with --offline-archives /exact/archives. Supply every complete named file and SHA256 in PROFILES.json. Choose2.3 explicitly when required; never infer an unreported author version.\n\nEdit all paths, complete task/alignment lists, scientific options and capacities in request-example.json before analysis. Use the same packaged JAR for setup export and the cohort runner.\n\n"+ACTION+"\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        writeJson(root.resolve("EXPORT.json"),Map.of("status","EXPORTED_WHATSHAP_SETUP_ONLY","installation_performed",false,"analysis_performed",false,"files",manifest));
    }
}
