/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** P006 independent software check with the published Vina release and a fixed human reference pair. */
public final class VinaCli {
    private VinaCli() {}
    private static final String HELP = """
            vina p006 --inputs DIR --executable PATH --out NEW [--timeout SECONDS]
              Compare the P006 human TULP3 and lithocholic acid reference pair with AutoDock Vina 1.1.2.
              Supply O75386.pdbqt and 9903.pdbqt from the fixed reference preparation.
              Use the upstream Linux x86-64 1.1.2-boost-new executable. One CPU. Default timeout 600 s.
              Independent software check only. AlphaFold v6 postdates P006. Original poses unavailable.
              Read WARNINGS.md and analysis-status.json first. See docs/literature/vina.md.
              SKIP3 restore inputs or runtime. FAIL2 correct the named problem and retry in a new directory.
            """;
    private static final String VERSION = "AutoDock Vina 1.1.2 (May 11, 2011)";
    static final String PROTEIN = "O75386.pdbqt", LIGAND = "9903.pdbqt";
    private static final String PROTEIN_SHA = "2991d59ad0560090e5dc383846920fa5431e22e0a138a67d67303275f9d97a63";
    private static final String LIGAND_SHA = "3229d053f71634cbf292d780e6f4a790992cb5012b23af4368759598418250c0";
    private static final String RUNTIME_SHA = "776a0f2553040bfd07c3f6a2bde0ff13edada27b79dacacffa9065e1c92bfa8b";
    // Fixed check. The published paper supplies neither coordinates of a pose nor search settings.
    private static final List<String> ARGS = List.of(
            "--receptor", PROTEIN, "--ligand", LIGAND,
            "--center_x", "-7.762", "--center_y", "7.738", "--center_z", "-16.0915",
            "--size_x", "24", "--size_y", "24", "--size_z", "24", "--cpu", "1",
            "--seed", "39695235", "--exhaustiveness", "8", "--num_modes", "9",
            "--energy_range", "3", "--out", "poses.pdbqt", "--log", "vina.log");

    private record Config(Path inputs, Path executable, Path out, int timeout) {}

    private static Config config(List<String> args) {
        if (args.isEmpty() || !args.get(0).equals("p006"))
            throw new IllegalArgumentException("Use the p006 operation");
        var options = new HashMap<String,String>();
        for (int i=1; i<args.size(); i+=2) {
            String key = args.get(i);
            if (!Set.of("--inputs","--executable","--out","--timeout").contains(key))
                throw new IllegalArgumentException("Unexpected argument " + key);
            if (i+1 == args.size() || args.get(i+1).isBlank() || args.get(i+1).startsWith("--"))
                throw new IllegalArgumentException("Missing value for " + key);
            if (options.put(key,args.get(i+1)) != null)
                throw new IllegalArgumentException("Repeated option " + key);
        }
        for (String key : List.of("--inputs","--executable","--out"))
            if (!options.containsKey(key)) throw new IllegalArgumentException("Supply " + key);
        String seconds = options.getOrDefault("--timeout","600");
        if (!seconds.matches("[1-9][0-9]{0,3}") || Integer.parseInt(seconds)>3600)
            throw new IllegalArgumentException("Use a whole timeout of 1 to 3600 seconds");
        return new Config(Path.of(options.get("--inputs")).toAbsolutePath(),
                Path.of(options.get("--executable")).toAbsolutePath(),
                Path.of(options.get("--out")).toAbsolutePath(),Integer.parseInt(seconds));
    }

    private static final class Missing extends IOException {
        private static final long serialVersionUID = 1L;
        Missing(String message) { super(message); }
    }

    static String digest(Path file) throws IOException {
        try {
            var hash = MessageDigest.getInstance("SHA-256");
            try (var in = new DigestInputStream(Files.newInputStream(file),hash)) {
                in.transferTo(OutputStream.nullOutputStream());
            }
            return HexFormat.of().formatHex(hash.digest());
        } catch (NoSuchAlgorithmException e) { throw new AssertionError(e); }
    }

    private static void check(Path file, String expected) throws IOException {
        if (!Files.isRegularFile(file) || Files.size(file)>5_000_000 || !digest(file).equals(expected))
            throw new IOException("SHA-256 mismatch for " + file.getFileName()
                    + ". Check the exact release and reference preparation in docs/literature/vina.md");
    }

    private static void execute(Path program, Path dir, List<String> args, String log, long deadline)
            throws IOException, InterruptedException {
        var command = new ArrayList<String>();
        command.add(program.toString());
        command.addAll(args);
        var builder = new ProcessBuilder(command).directory(dir.toFile()).redirectErrorStream(true)
                .redirectOutput(dir.resolve(log).toFile());
        builder.environment().put("LC_ALL","C");
        Process process;
        try {
            process = builder.start();
        } catch (IOException e) {
            throw new Missing("The Vina runtime could not start. Check Linux execution permissions");
        }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(Math.max(0,deadline-System.nanoTime()),TimeUnit.NANOSECONDS))
                throw new IOException("Vina timed out. Check CPU availability and --timeout");
            if (process.exitValue()!=0)
                throw new IOException("Vina exited with code " + process.exitValue() + ". Check " + log);
        } finally {
            if (process.isAlive()) process.destroyForcibly().waitFor();
        }
    }

    private static int fit(Config c, Path tmp) throws IOException, InterruptedException {
        Path receptor=c.inputs.resolve(PROTEIN), ligand=c.inputs.resolve(LIGAND);
        for (Path path : List.of(receptor,ligand,c.executable)) {
            if (Files.notExists(path)) throw new Missing("Missing " + path.getFileName());
            if (!Files.isRegularFile(path)) throw new IOException("Expected a regular file for " + path.getFileName());
        }
        check(receptor,PROTEIN_SHA);
        check(ligand,LIGAND_SHA);
        check(c.executable,RUNTIME_SHA);
        if (!System.getProperty("os.name").equals("Linux") ||
                !Set.of("amd64","x86_64").contains(System.getProperty("os.arch")) ||
                !Files.isExecutable(c.executable))
            throw new Missing("Use the approved Linux x86-64 executable on a permitted host");
        Files.copy(receptor,tmp.resolve(PROTEIN));
        Files.copy(ligand,tmp.resolve(LIGAND));
        check(tmp.resolve(PROTEIN),PROTEIN_SHA);
        check(tmp.resolve(LIGAND),LIGAND_SHA);
        long deadline=System.nanoTime()+TimeUnit.SECONDS.toNanos(c.timeout);
        execute(c.executable,tmp,List.of("--version"),"version.txt",deadline);
        if (!VERSION.equals(Files.readString(tmp.resolve("version.txt")).strip()))
            throw new IOException("Unexpected Vina runtime version");
        execute(c.executable,tmp,ARGS,"console.txt",deadline);
        check(tmp.resolve(PROTEIN),PROTEIN_SHA);
        check(tmp.resolve(LIGAND),LIGAND_SHA);
        check(c.executable,RUNTIME_SHA);
        int poses = VinaResults.write(tmp);
        Files.writeString(tmp.resolve("runtime.tsv"),"version\tcpu\tseed\tpose_count\texecutable_sha256\treceptor_sha256\tligand_sha256\tposes_sha256\n"
                + VERSION + "\t1\t39695235\t" + poses + "\t" + RUNTIME_SHA + "\t" + PROTEIN_SHA + "\t"
                + LIGAND_SHA + "\t" + digest(tmp.resolve("poses.pdbqt")) + "\n");
        Files.writeString(tmp.resolve("options.tsv"),"option\tvalue\n");
        for (int i=0;i<ARGS.size();i+=2)
            Files.writeString(tmp.resolve("options.tsv"),ARGS.get(i)+"\t"+ARGS.get(i+1)+"\n",StandardOpenOption.APPEND);
        return poses;
    }

    private static int analyze(Config c, PrintStream out, PrintStream err) throws IOException {
        Path destination=Files.createDirectory(c.out);
        Path tmp=Files.createDirectory(destination.resolve("work"));
        int exit=0;
        String message;
        var published=new ArrayList<Path>();
        try {
            int poses=fit(c,tmp);
            for (String file : List.of("runtime.tsv","options.tsv","vina.log","poses.pdbqt","poses.tsv"))
                published.add(Files.move(tmp.resolve(file),destination.resolve(file)));
            message="WARNING. Independent P006 software check only. AlphaFold v6 postdates the paper. "
                    + "Original preparation, settings and poses were unavailable. "
                    + "Do not interpret scores as measured affinity. Review all " + poses + " predicted poses.";
        } catch (Missing e) {
            exit=3;
            message="SKIP3. "+e.getMessage()+". Restore both prepared files and Vina 1.1.2 where permitted. "
                    + "Otherwise leave this analysis skipped. See docs/literature/vina.md.";
        } catch (IOException | InterruptedException e) {
            if (e instanceof InterruptedException) Thread.currentThread().interrupt();
            exit=2;
            message="FAIL2. "+e.getMessage()+". Check inputs and permissions and retry in a new directory.";
        } finally {
            for (String file : List.of("version.txt","console.txt")) {
                Path log=tmp.resolve(file);
                if (Files.isRegularFile(log)) Files.move(log,destination.resolve(file));
            }
            for (String file : List.of(PROTEIN,LIGAND,"runtime.tsv","options.tsv","vina.log","poses.pdbqt","poses.tsv"))
                Files.deleteIfExists(tmp.resolve(file));
            Files.delete(tmp);
        }
        if (exit!=0) for (Path file:published) Files.delete(file);
        Files.writeString(destination.resolve("WARNINGS.md"),"# P006 AutoDock Vina\n\n"+message+"\n");
        String status=exit==0?"completed-with-warnings":exit==3?"skipped":"failed";
        Files.writeString(destination.resolve("analysis-status.json"),
                "{\"status\":\""+status+"\",\"exit_code\":"+exit+"}\n");
        err.println(message);
        if (exit==0) out.println("Wrote P006 results to "+destination);
        return exit;
    }

    public static int run(String[] arguments, PrintStream out, PrintStream err) {
        var args=Arrays.stream(arguments).filter(x -> !x.equals("--no-config") && !x.equals("--no-log")).toList();
        if (args.equals(List.of("--help")) || args.equals(List.of("-h"))) {
            out.print(HELP);
            return 0;
        }
        try {
            return analyze(config(args),out,err);
        } catch (IOException | IllegalArgumentException e) {
            err.println("FAIL2. "+e.getMessage()+". Use vina --help and a new output directory.");
            return 2;
        }
    }

    public static void main(String[] args) {
        System.exit(run(args,System.out,System.err));
    }
}
