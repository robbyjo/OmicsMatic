/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.AccessDeniedException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.nio.file.StandardOpenOption;
import java.nio.file.attribute.PosixFilePermissions;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.regex.Pattern;

import static org.jlinalg.cli.DepictEnrichment.require;
import static org.jlinalg.cli.NextflowFiles.*;

/** Original DEPICT v1 rel194 enrichment on prepared loci and their matched background. */
public final class DepictToolsCli {
    private static final String HELP = """
            DepictToolsCli --gene-sets|--tissues RELEASE_DIR LOCI.tsv MATCHED_BACKGROUND_DIR THREADS NEW_DIR
            DepictToolsCli --verify SAVED_DIR
            """;
    private static final String ACTION = """
            Exit 3: skip the analysis until the permitted Linux Java runtime, exact release and prepared inputs are available.
            Exit 2: inspect FAILURE.json, stdout.txt and stderr.txt. Correct the input or runtime error and retry in a new directory.
            Use results after COMPLETED.json and --verify. DEPICT randomly samples background loci without an exposed seed.
            Repeated fits can produce different P values and FDR bands. The printed nominal P values are rounded.
            """;
    private static final String SETS = "data/reconstituted_genesets/";
    private static final String TISSUE = "data/tissue_expression/GPL570EnsemblGeneExpressionPerTissue_DEPICT20130820_z_withmeshheader";
    private static final String MAPPING = "data/mapping_and_annotation_files/";
    private static final Pattern PERM = Pattern.compile("permutation([1-9][0-9]{0,2})\\.txt\\.gz");
    private static final String MARKER = "DEPICT_v1_rel194_prepared_loci";
    private DepictToolsCli() {}
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String text) { super(text); }
    }

    public static void main(String[] args) { System.exit(run(args,System.out,System.err)); }

    static int run(String[] args, PrintStream out, PrintStream err) {
        Path root=null;
        try {
            if (args.length==1 && args[0].equals("--help")) { out.print(HELP+ACTION); return 0; }
            if (args.length==2 && args[0].equals("--verify")) {
                verify(absolute(args[1])); out.println("Verified saved DEPICT enrichment."); return 0;
            }
            require(args.length==6 && List.of("--tissues","--gene-sets").contains(args[0]), HELP);
            boolean tissues=args[0].equals("--tissues");
            Path release=absolute(args[1]), loci=absolute(args[2]), background=absolute(args[3]), dest=absolute(args[5]);
            int threads=Integer.parseInt(args[4]);
            require(threads>0, "Supply a positive thread count");
            directory(dest.getParent());
            require(!dest.startsWith(release) && !dest.startsWith(background), "Place results outside the release and input directories");
            if (dest.getFileSystem().supportedFileAttributeViews().contains("posix"))
                Files.createDirectory(dest,PosixFilePermissions.asFileAttribute(PosixFilePermissions.fromString("rwx------")));
            else Files.createDirectory(dest);
            root=dest;
            Files.writeString(dest.resolve("WARNINGS.md"),ACTION,StandardOpenOption.CREATE_NEW);
            if (!System.getProperty("os.name").equals("Linux")) throw new Unavailable("Use the qualified Linux runtime for fitting. Saved verification is portable.");
            if (!Files.isDirectory(release) || !Files.isRegularFile(loci) || !Files.isDirectory(background))
                throw new Unavailable("Supply the prepared DEPICT release, seven-column loci and matched background directory.");
            var lock=checkRelease(release);
            Path inputs=Files.createDirectory(dest.resolve("inputs"));
            Path selected=inputs.resolve("loci.tsv");
            GctbWorkflowData.copy(loci,selected,1L<<30);
            int n=DepictEnrichment.loci(selected,false);
            require(n>=10, "Original DEPICT needs at least ten independent loci");
            String group="nloci"+n+DepictEnrichment.BACKGROUND_SUFFIX;
            require(background.getFileName().toString().equals(group),"Prepared locus count and matched background name differ. Expected "+group);
            Path captured=Files.createDirectory(inputs.resolve(group));
            int fileCount=captureBackground(background,captured);
            List<String> command=arguments(tissues,release,selected,captured,dest,threads);
            writeJson(dest.resolve("request.json"),Map.of("mode",args[0],"command",command,"release_files",lock,
                    "prepared_loci",n,"background_files",fileCount,"threads",threads));
            var inputPins=inventory(inputs);
            Path stdout=dest.resolve("stdout.txt"), stderr=dest.resolve("stderr.txt");
            var worker=new ProcessBuilder(command).directory(dest.toFile()).redirectOutput(stdout.toFile()).redirectError(stderr.toFile());
            worker.environment().remove("JAVA_TOOL_OPTIONS");
            worker.environment().remove("JDK_JAVA_OPTIONS");
            worker.environment().remove("_JAVA_OPTIONS");
            Process process=worker.start();
            int exit;
            try { exit=process.waitFor(); }
            catch (InterruptedException e) { process.destroyForcibly(); Thread.currentThread().interrupt(); throw e; }
            require(exit==0,"Original release returned "+exit);
            DepictEnrichment.checkWorker(stdout,stderr);
            var audit=DepictEnrichment.audit(dest.resolve(DepictEnrichment.filename(tissues)),tissues);
            require(inputPins.equals(inventory(inputs)) && lock.equals(checkRelease(release)),"Captured inputs or release changed during the fit");
            writeJson(dest.resolve("COMPLETED.pending"),Map.of("profile",MARKER,"mode",args[0],"audit",audit,"files",inventory(dest)));
            Files.move(dest.resolve("COMPLETED.pending"),dest.resolve("COMPLETED.json"),StandardCopyOption.ATOMIC_MOVE);
            out.println("DEPICT enrichment completed: "+dest.resolve(DepictEnrichment.filename(tissues)));
            return 0;
        } catch (Exception | OutOfMemoryError e) {
            int code=e instanceof Unavailable || e instanceof AccessDeniedException ? 3 : 2;
            err.println((code==3?"SKIP3: ":"FAIL2: ")+e.getMessage()+"\n"+ACTION);
            if (root!=null) {
                try { writeJson(root.resolve("FAILURE.json"),Map.of("exit",code,"message",e.toString(),"required_action",ACTION)); }
                catch (IOException failure) { err.println("Could not write failure details: "+failure.getMessage()); }
            }
            return code;
        }
    }

    private static Path absolute(String p) { return Path.of(p).toAbsolutePath().normalize(); }

    private static Map<String,Pin> checkRelease(Path root) throws IOException {
        var result=new TreeMap<String,Pin>();
        var resource=DepictToolsCli.class.getResourceAsStream("/org/jlinalg/omics/depict194/runtime-reference.tsv");
        require(resource!=null,"Packaged release lock is missing");
        try (var rows=new BufferedReader(new InputStreamReader(resource,StandardCharsets.UTF_8))) {
            for (String line; (line=rows.readLine())!=null;) {
                String[] fields=line.split("\t",-1);
                require(fields.length==3,"Invalid packaged DEPICT release lock");
                var expected=new Pin(Long.parseLong(fields[1]),fields[0]);
                Path p=root.resolve(fields[2]);
                if (Files.notExists(p)) throw new Unavailable("Missing DEPICT release member "+fields[2]);
                require(pin(p,expected.bytes(),()->{}).equals(expected),"Changed DEPICT release member "+fields[2]);
                require(result.put(fields[2],expected)==null,"Duplicate packaged release member");
            }
        }
        require(result.containsKey("src/java/dist/Depict.jar") && result.containsKey(SETS+"reconstituted_genesets_150901.binary.dat"),"Incomplete packaged lock");
        return result;
    }

    private static int captureBackground(Path source, Path dest) throws IOException {
        directory(source);
        int count=0;
        try (var paths=Files.list(source)) {
            for (Path p:paths.sorted().toList()) {
                String name=p.getFileName().toString();
                // Release 194 attempts to decompress every name containing "permutation".
                if (!name.contains("permutation")) continue;
                var match=PERM.matcher(name);
                require(match.matches() && Integer.parseInt(match.group(1))<=500,"Unexpected permutation identity: "+name);
                Path target=dest.resolve(name);
                GctbWorkflowData.copy(p,target,64L<<20);
                DepictEnrichment.loci(target,true);
                count++;
            }
        }
        require(count>=450 && count<=500,"Fewer than 90% of the 500 configured background files are available, or extra files were supplied");
        return count;
    }

    private static List<String> arguments(boolean tissues,Path r,Path loci,Path bg,Path dest,int threads) {
        String matrix=tissues?"reconstituted_genesets_example.txt":"reconstituted_genesets_150901.binary";
        var args=new ArrayList<>(List.of(Path.of(System.getProperty("java.home"),"bin","java").toString(),"-Xms512M","-Xmx16000M",
                "-XX:+UseParallelGC","-XX:ParallelGCThreads=3","-jar",r.resolve("src/java/dist/Depict.jar").toString(),
                bg.toString()+"/",loci.toString(),"enrichment","0",tissues?"0":"1",tissues?"1":"0",Integer.toString(threads),
                dest.toString(),r.resolve(SETS+matrix).toString(),r.resolve(MAPPING+"GPL570ProbeENSGInfo+HGNC_reformatted.txt").toString(),
                r.resolve(TISSUE+".txt").toString(),"10","50","500","25000000","35000000"));
        for (String f:List.of(MAPPING+"GO.terms_alt_ids_withoutheader.tab",MAPPING+"VOC_MammalianPhenotype.rpt",MAPPING+"inweb_mapping.tab",
                TISSUE+"_mapping.txt",MAPPING+"2012-08-08-IlluminaAll96PercentIdentity-ProbeAnnotation-ProbesWithWrongMappingLengthFilteredOut-EnsemblAnnotation.txt",
                MAPPING+"eQTLProbesFDR0.05.txt")) args.add(r.resolve(f).toString());
        args.add("0"); args.add("");
        return args;
    }

    private static Map<String,Pin> inventory(Path dir) throws IOException {
        var result=new TreeMap<String,Pin>();
        try (var files=Files.walk(dir)) {
            for (Path f:files.toList()) {
                require(!Files.isSymbolicLink(f),"Symbolic link in saved result: "+f);
                if (Files.isDirectory(f) || f.equals(dir.resolve("COMPLETED.json"))) continue;
                result.put(dir.relativize(f).toString().replace('\\','/'),pin(f,1L<<30,()->{}));
            }
        }
        return result;
    }

    private static void verify(Path root) throws IOException {
        directory(root);
        Map<?,?> result=object(json(root.resolve("COMPLETED.json"),4<<20));
        require(MARKER.equals(result.get("profile")) && !Files.exists(root.resolve("FAILURE.json")),"Saved fit is incomplete");
        String mode=text(result.get("mode"));
        require(List.of("--tissues","--gene-sets").contains(mode),"Unknown saved DEPICT mode");
        boolean tissues=mode.equals("--tissues");
        var request=object(json(root.resolve("request.json"),2<<20));
        require(mode.equals(request.get("mode")),"Request and output mode differ");
        DepictEnrichment.checkWorker(root.resolve("stdout.txt"),root.resolve("stderr.txt"));
        var audit=DepictEnrichment.audit(root.resolve(DepictEnrichment.filename(tissues)),tissues);
        require(NextflowJson.json(audit).equals(NextflowJson.json(result.get("audit"))),"Saved enrichment audit differs");
        require(NextflowJson.json(inventory(root)).equals(NextflowJson.json(result.get("files"))),"Saved files differ from the completion record");
    }
}
