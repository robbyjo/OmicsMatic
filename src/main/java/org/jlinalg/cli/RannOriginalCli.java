/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

final class RannOriginalCli {
    static final String HELP = """
            rann nn2-original --data DATA.tsv [--query QUERY.tsv] [--k N]
              [--treetype kd|bd] [--searchtype standard|priority|radius] [--eps E] [--radius R] --out NEW
              [--version 2.6.2|2.6.3] [--rscript PATH] [--r-library DIR] [--timeout-seconds 3600]
            Input TSV starts with id and has ordered numeric coordinate columns. Query defaults to data,
            including self, k to min(10, number of data points), treetype to kd, searchtype to standard,
            and eps and radius to zero. Radius searches use Euclidean distance and return k rows per query.
            neighbors.tsv reports query_id, rank, index (1-based), neighbor_id, distance. An empty radius
            slot has index 0, neighbor_id NA and distance sqrt(DBL_MAX). Check settings.tsv and WARNINGS.md.
            Select the study release 2.6.2 (default) or 2.6.3. See docs/literature/rann/ORIGINAL.md.
            """;
    private static final Set<String> OPTIONS = Set.of("data","query","k","treetype","searchtype","eps",
            "radius","version","rscript","r-library","timeout-seconds","out");
    private static final String SETUP = "Install the requested RANN using tools/literature/rann/runtime_install.py "
            + "or supply its matching --rscript and --r-library. See docs/literature/rann/ORIGINAL.md.";

    private RannOriginalCli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("--help","-h","help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("rann","nn2-original",opts,out,err,
                    (work, manifest, warnings) -> execute(opts,work,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See rann nn2-original --help.");
            return 2;
        }
    }

    private static String choice(Map<String,String> opts, String key, String fallback, String... choices) throws IOException {
        String value = opts.getOrDefault(key,fallback);
        if (!List.of(choices).contains(value)) throw new IOException("Choose --" + key + " from " + String.join(", ",choices));
        return value;
    }

    private static double nonnegative(Map<String,String> opts, String key) throws IOException {
        double value;
        try { value = Double.parseDouble(opts.getOrDefault(key,"0")); }
        catch (NumberFormatException e) { throw new IOException("Expected finite nonnegative --" + key); }
        if (!Double.isFinite(value) || value < 0) throw new IOException("Expected finite nonnegative --" + key);
        return value;
    }

    private static Path file(Map<String,String> opts, String key) throws IOException {
        Path path = Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new IOException("Missing --" + key + " point table " + path);
        return path;
    }

    private static void execute(Map<String,String> opts, Path work, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        String version = choice(opts,"version","2.6.2","2.6.2","2.6.3");
        String tree = choice(opts,"treetype","kd","kd","bd");
        String search = choice(opts,"searchtype","standard","standard","priority","radius");
        double eps = nonnegative(opts,"eps"), radius = nonnegative(opts,"radius");
        Path source = file(opts,"data");
        Path queries = opts.containsKey("query") ? file(opts,"query") : null;
        var data = RannInputs.read(source);
        var q = queries == null ? data : RannInputs.read(queries);
        if (!data.axes().equals(q.axes())) throw new IOException("Query coordinate names and order must match --data");
        int n = data.ids().size();
        int k = FollowupSupport.integer(opts,"k",Math.min(10,n),1,n);
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",3600,1,604800);
        if ((long) q.ids().size()*k > Integer.MAX_VALUE)
            throw new IOException("RANN requires k times the query count to fit in a 32-bit integer; split the queries");
        if (tree.equals("bd")) RannInputs.checkBdCoordinates(data);
        String lib = opts.getOrDefault("r-library",System.getenv().getOrDefault("RANN_R_LIBRARY",""));
        if (!lib.isBlank()) {
            Path path = Path.of(lib).toAbsolutePath().normalize();
            if (!Files.isDirectory(path)) throw new VariantScoreAnalysis.Unavailable("Requested R library is unavailable. " + SETUP);
            lib = path.toString();
        }
        String r = FollowupSupport.executable(opts.getOrDefault("rscript",System.getenv().getOrDefault("RANN_RSCRIPT","Rscript")));
        manifest.put("requested_rann",version);
        manifest.put("data_sha256",FollowupSupport.hash(source));
        if (queries != null) manifest.put("query_sha256",FollowupSupport.hash(queries));
        Path stage = Files.createTempDirectory(work,".rann-");
        try {
            Path bridge = stage.resolve("original.R");
            try (var input = RannOriginalCli.class.getResourceAsStream("/org/jlinalg/cli/rann/original.R")) {
                if (input == null) throw new IOException("Packaged original.R missing; restore the application JAR");
                Files.copy(input,bridge);
            }
            Path normalizedData = stage.resolve("data.tsv"), normalizedQueries = stage.resolve("query.tsv");
            writeMatrix(data, normalizedData);
            if (queries != null) writeMatrix(q, normalizedQueries);
            List<String> command = List.of(r,"--vanilla",bridge.toString(),version,lib,normalizedData.toString(),
                    queries == null ? "" : normalizedQueries.toString(),Integer.toString(k),tree,search,
                    Double.toString(radius),Double.toString(eps),work.toAbsolutePath().toString());
            runProcess(command,stage,work.getParent().resolve("original.log"),timeout);
            for (String name : List.of("neighbors.tsv","settings.tsv")) {
                Path path = work.resolve(name);
                if (!Files.isRegularFile(path) || Files.size(path) == 0) throw new IOException("RANN omitted " + name + "; inspect original.log");
            }
            Path notes = work.resolve("source-warnings.txt");
            if (Files.isRegularFile(notes)) warnings.addAll(Files.readAllLines(notes));
        } finally { FollowupSupport.removeTree(stage); }
    }
    private static void writeMatrix(RannInputs.Matrix matrix, Path destination) throws IOException {
        try (var out = Files.newBufferedWriter(destination)) {
            out.write("id");
            for (int d = 0; d < matrix.axes().size(); d++) out.write("\taxis" + (d+1));
            out.write("\n");
            for (int i = 0; i < matrix.ids().size(); i++) {
                out.write(matrix.ids().get(i));
                for (double coordinate : matrix.points()[i]) {
                    out.write('\t');
                    out.write(Double.toString(coordinate));
                }
                out.write('\n');
            }
        }
    }
    private static void runProcess(List<String> command, Path stage, Path log, int timeout) throws Exception {
        Process process;
        try { process = new ProcessBuilder(command).directory(stage.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start(); }
        catch (IOException e) { throw new VariantScoreAnalysis.Unavailable("Unable to start Rscript. " + SETUP); }
        try {
            process.getOutputStream().close();
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("RANN timed out; inspect original.log or raise --timeout-seconds");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
        }
        if (process.exitValue() != 0) {
            String detail;
            try (var lines = Files.lines(log)) { detail = lines.filter(line -> !line.isBlank()).reduce((a,b) -> b).orElse("Rscript exited without a diagnostic"); }
            if (process.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(detail + ". " + SETUP);
            throw new IOException(detail + ". Check numeric point coordinates and options; inspect original.log");
        }
    }
}
