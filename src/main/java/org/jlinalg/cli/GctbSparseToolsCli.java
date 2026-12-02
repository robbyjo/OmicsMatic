/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.AccessDeniedException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.nio.file.StandardOpenOption;
import java.nio.file.attribute.PosixFilePermissions;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.stream.IntStream;
import org.jlinalg.gwas.GctbSparseLd;
import static org.jlinalg.cli.GctbWorkflowAudit.require;
import static org.jlinalg.cli.NextflowFiles.*;

/** GCTB 2.05beta sparse SBayesR using the published chromosome-wise four-component fit. */
public final class GctbSparseToolsCli {
    private GctbSparseToolsCli() { }
    private static final long MEMBER = 64L << 30, TOTAL = 512L << 30;
    private static final String PROFILE = "GCTB205_P140_FOUR_COMPONENT_SPARSE_WEIGHTS";
    private static final String HELP = """
            GctbSparseToolsCli --fit BINDING.json GWAS.ma LD_DIRECTORY CHROMOSOME|all NEW_DIRECTORY
            GctbSparseToolsCli --fit-weights BINDING.json GWAS.ma LD_DIRECTORY CHROMOSOME|all NEW_DIRECTORY
            GctbSparseToolsCli --verify SAVED_DIRECTORY
            GctbSparseToolsCli --replay SAVED_DIRECTORY BINDING.json NEW_DIRECTORY
            Bind the exact Linux executable with GctbToolsCli --bind-runtime GCTB --out NEW_DIRECTORY.
            """;
    private static final String ACTION = """
            SKIP3 (exit 3). Skip the dependent analysis until the permitted GCTB 2.05beta Linux runtime, prepared summary and requested chromosome LD files are available.
            FAIL2 (exit 2). Inspect FAILURE.json and chr*/worker/stdout.log and stderr.log. Fix data, integrity, capacity or numerical problems and retry into a new directory.
            Require COMPLETED.json and successful --verify before using weights.snpRes. Check excluded SNP counts and effect alleles. These are SNP weights; individual scoring needs authorized genotypes.
            """;

    public static void main(String[] args) { System.exit(run(args)); }

    private static int run(String[] args) {
        Path root = null;
        try {
            if (args.length == 1 && args[0].equals("--help")) {
                System.out.print(HELP + ACTION);
                return 0;
            }
            if (args.length == 2 && args[0].equals("--verify")) {
                verify(path(args[1]));
                System.out.println("Verified the complete selected chromosome set and original SNP weights.");
                System.out.print(Files.readString(path(args[1]).resolve("RESULT-SCOPE.txt")));
                return 0;
            }
            boolean replay = args.length == 4 && args[0].equals("--replay");
            boolean weightsOnly = args.length == 6 && args[0].equals("--fit-weights");
            require(replay || weightsOnly || (args.length == 6 && args[0].equals("--fit")), HELP);
            Path saved = replay ? path(args[1]) : null;
            var prior = replay ? verify(saved) : null;
            String selection = replay ? text(prior.get("chromosomes")) : args[4];
            if (replay) weightsOnly = Boolean.TRUE.equals(prior.get("weights_only"));
            List<Integer> chromosomes = chromosomes(selection);
            Path binding = path(args[replay ? 2 : 1]);
            Path gwas = replay ? saved.resolve("inputs/summary.ma") : path(args[2]);
            Path ld = replay ? saved.resolve("inputs/ld") : path(args[3]);
            Path dest = path(args[args.length-1]);
            directory(dest.getParent());
            require(!dest.startsWith(ld) && (saved == null || !dest.startsWith(saved)), "Output must be outside the input directories");
            if (dest.getFileSystem().supportedFileAttributeViews().contains("posix")) {
                Files.createDirectory(dest, PosixFilePermissions.asFileAttribute(PosixFilePermissions.fromString("rwx------")));
            } else Files.createDirectory(dest);
            root = dest;
            Files.writeString(root.resolve("WARNINGS.md"),ACTION,StandardOpenOption.CREATE_NEW);
            GctbWorkflowRuntime.allowedHost();
            var runtime = new GctbWorkflowRuntime.Context(binding);
            copy(binding,root.resolve("binding.json"));
            var input = Files.createDirectory(root.resolve("inputs"));
            Files.createDirectory(input.resolve("ld"));
            copy(gwas,input.resolve("summary.ma"));
            for (int c : chromosomes) for (String ext : List.of("info","bin")) {
                String member = filename(c) + "." + ext;
                copy(ld.resolve(member),input.resolve("ld").resolve(member));
            }
            var captured = inventory(input);
            writeJson(root.resolve("INPUTS.json"),captured);
            var refs = references(root,chromosomes);
            var summary = summary(root,refs);
            var audit = new TreeMap<String,Object>();
            var limits = GctbWorkflowRuntime.processLimits(MEMBER,TOTAL,100000,259200);
            for (int c : chromosomes) {
                var region = Files.createDirectory(root.resolve("chr"+c));
                Files.createDirectory(region.resolve("worker"));
                List<String> argv = List.of("--sbayes","R","--ldm","../../inputs/ld/"+filename(c),
                        "--pi","0.95,0.02,0.02,0.01","--gamma","0.0,0.01,0.1,1","--gwas-summary","../../inputs/summary.ma",
                        "--chain-length","10000","--burn-in","2000","--out-freq","10","--out","weights");
                var process = new LinkedHashMap<String,Object>();
                int exit;
                try {
                    exit = GctbWorkflowRuntime.execute(GctbWorkflowRuntime.constrainedCommand(runtime,argv,1,40L<<30),
                            1,region,limits,process,runtime::quick);
                } finally { writeJson(region.resolve("PROCESS.json"),process); }
                require(exit == 0,"Original GCTB exited " + exit + " for chromosome " + c);
                var result = GctbSparseAudit.check(region.resolve("worker"),refs.get(c),summary,weightsOnly);
                audit.put(Integer.toString(c),result);
                System.out.println("Chromosome " + c + " retained " + result.get("retained_snps") + " SNPs of " + result.get("reference_snps"));
            }
            runtime.full();
            require(captured.equals(inventory(input)),"Captured inputs changed during execution");
            if (replay) require(science(root,chromosomes).equals(science(saved,chromosomes)), "Fresh scientific outputs differ from saved fit");
            String scope = notice(audit,weightsOnly);
            Files.writeString(root.resolve("RESULT-SCOPE.txt"),scope,StandardOpenOption.CREATE_NEW);
            Files.writeString(root.resolve("WARNINGS.md"),scope,StandardOpenOption.APPEND);
            System.out.print(scope);
            writeJson(root.resolve("COMPLETED.pending"),Map.of("profile",PROFILE,"chromosomes",selection,"audit",audit,
                    "files",inventory(root),"replayed",replay,"weights_only",weightsOnly));
            Files.move(root.resolve("COMPLETED.pending"),root.resolve("COMPLETED.json"),StandardCopyOption.ATOMIC_MOVE);
            System.out.println("Completed sparse SBayesR weights for the requested chromosomes in " + root);
            return 0;
        } catch (Exception | OutOfMemoryError e) {
            int code = e instanceof GctbWorkflowRuntime.Unavailable || e instanceof AccessDeniedException ? 3 : 2;
            String error = (code == 3 ? "SKIP3 " : "FAIL2 ") + e;
            System.err.println(error + "\n" + ACTION);
            if (root != null) try {
                writeJson(root.resolve("FAILURE.json"),Map.of("exit",code,"error",error,"required_action",ACTION));
            } catch (IOException failure) { System.err.println("Could not record failure: " + failure); }
            return code;
        }
    }

    private static Path path(String value) { return Path.of(value).toAbsolutePath().normalize(); }
    private static String filename(int c) { return "band_chr"+c+".ldm.sparse"; }
    private static List<Integer> chromosomes(String selection) throws IOException {
        if (selection.equals("all")) return IntStream.rangeClosed(1,22).boxed().toList();
        int c = Integer.parseInt(selection);
        require(c >= 1 && c <= 22 && selection.equals(Integer.toString(c)), "Choose chromosome 1 through 22 or all");
        return List.of(c);
    }
    private static void copy(Path source, Path dest) throws IOException {
        if (Files.notExists(source)) throw new GctbWorkflowRuntime.Unavailable("Missing required input " + source);
        GctbWorkflowData.copy(source,dest,MEMBER);
    }
    private static Map<String,Pin> inventory(Path path) throws IOException {
        var map = new TreeMap<String,Pin>();
        for (var entry : tree(path,100000,TOTAL,MEMBER,()->{}).entrySet()) {
            require(entry.getValue().kind().equals("file"),"Expected regular captured files");
            map.put(entry.getKey(),entry.getValue().pin());
        }
        return map;
    }
    private static Map<Integer,GctbSparseLd.Reference> references(Path root, List<Integer> chromosomes) throws IOException {
        var refs = new TreeMap<Integer,GctbSparseLd.Reference>();
        for (int c : chromosomes) {
            Path dir = root.resolve("inputs/ld");
            var ref = GctbSparseLd.readInfo(dir.resolve(filename(c)+".info"));
            require(ref.variants().get(0).chromosome() == c, "LD metadata chromosome differs from selected chromosome");
            GctbSparseLd.validate(ref,dir.resolve(filename(c)+".bin"));
            refs.put(c,ref);
        }
        return refs;
    }
    private static GctbSparseAudit.Summary summary(Path root, Map<Integer,GctbSparseLd.Reference> refs) throws IOException {
        var wanted = new HashSet<String>();
        for (var ref : refs.values()) for (var v : ref.variants()) {
            require(wanted.add(v.id()),"Ambiguous SNP ID across reference chromosomes");
        }
        return GctbSparseAudit.readSummary(root.resolve("inputs/summary.ma"),wanted);
    }
    private static Map<String,Pin> science(Path root, List<Integer> chromosomes) throws IOException {
        var result = new TreeMap<String,Pin>();
        for (int c : chromosomes) {
            var files = inventory(root.resolve("chr"+c+"/worker"));
            files.remove("stdout.log"); files.remove("stderr.log");
            files.forEach((name,pin) -> result.put(c+"/"+name,pin));
        }
        return result;
    }
    private static String notice(Map<String,Object> audit, boolean weightsOnly) throws IOException {
        var out = new StringBuilder(weightsOnly ? "SNP WEIGHTS ONLY.\n" : "Strict mixture-count verification passed.\n");
        for (var entry : audit.entrySet()) {
            var deficits = object(object(entry.getValue()).get("mixture_count_deficits_by_zero_based_iteration"));
            if (!deficits.isEmpty()) out.append("WARNING: chromosome ").append(entry.getKey())
                    .append(" has incomplete mixture counts. Exclude affected counts from inference. Zero-based iteration and deficit: ")
                    .append(NextflowJson.json(deficits)).append('\n');
        }
        return out.toString();
    }
    private static Map<?,?> verify(Path root) throws IOException {
        require(!Files.exists(root.resolve("FAILURE.json")),"Failed chromosome set has no completed result");
        var record = object(json(root.resolve("COMPLETED.json"),64<<20));
        require(PROFILE.equals(record.get("profile")),"Unrecognized model profile");
        require(record.get("weights_only") instanceof Boolean,"Missing sparse fit result scope");
        boolean weightsOnly = Boolean.TRUE.equals(record.get("weights_only"));
        String selection = text(record.get("chromosomes"));
        var chromosomes = chromosomes(selection);
        var files = inventory(root);
        files.remove("COMPLETED.json");
        GctbWorkflowRuntime.same(record.get("files"),files,"Saved sparse-fit inventory differs");
        GctbWorkflowRuntime.binding(root.resolve("binding.json"),false);
        GctbWorkflowRuntime.same(json(root.resolve("INPUTS.json"),64<<20),inventory(root.resolve("inputs")),"Captured input hashes differ");
        var refs = references(root,chromosomes);
        var summary = summary(root,refs);
        var result = new TreeMap<String,Object>();
        for (int c : chromosomes) result.put(Integer.toString(c),GctbSparseAudit.check(root.resolve("chr"+c+"/worker"),refs.get(c),summary,weightsOnly));
        GctbWorkflowRuntime.same(record.get("audit"),result,"Saved sparse-fit audit differs");
        String scope = notice(result,weightsOnly);
        require(Files.readString(root.resolve("RESULT-SCOPE.txt")).equals(scope) && Files.readString(root.resolve("WARNINGS.md")).endsWith(scope),"Missing mixture-count warning or result scope");
        return record;
    }
}
