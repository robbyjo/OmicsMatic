/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Runs the release identified by P100 and verifies its observed selection and rendered PDF. */
final class CcplotrOriginal {
    static final String HELP = """
            ccplotr original --interactions FILE --option A|B|C --out NEW [--expression FILE]
              [--top N] [--palette NAME] [--cell-colors FILE] [--cex N] [--legend true|false]
              [--scale true|false] [--plot-width INCHES] [--plot-height INCHES]
              [--rscript EXECUTABLE] [--library DIRECTORY] [--timeout-seconds N]
            Interactions: source,target,ligand,receptor,score. Option C requires cell_type,gene,mean_exp.
            Named cell colors use cell_type,color. TSV, CSV and gzip are supported.
            Provide an R installation with CCPlotR 0.99.3. Missing inputs or runtime produce SKIP3.
            All modes write plot.pdf, links.tsv, chords.tsv, sector-layout.tsv and runtime.tsv. B and C also write sectors.tsv.
            """;
    private static final Set<String> OPTIONS = Set.of("interactions","expression","option","out","top","palette",
            "cell-colors","cex","legend","scale","plot-width","plot-height","rscript","library","timeout-seconds");

    private CcplotrOriginal() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts = FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("ccplotr","original",opts,out,err,
                    (dir,manifest,warnings) -> execute(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See ccplotr original --help.");
            return 2;
        }
    }

    private static String input(Map<String,String> opts, String key, boolean required) throws IOException {
        if (!opts.containsKey(key)) {
            if (required) throw new NoSuchFileException("Supply --" + key + " with the required table");
            return "";
        }
        Path p = Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new NoSuchFileException(p.toString());
        return p.toString();
    }

    private static void execute(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        String mode = opts.getOrDefault("option","A");
        if (!Set.of("A","B","C").contains(mode)) throw new IllegalArgumentException("--option must be A, B or C");
        String interactions = input(opts,"interactions",true);
        if (!mode.equals("C") && opts.containsKey("expression")) throw new IllegalArgumentException("--expression applies to option C");
        String expression = input(opts,"expression",mode.equals("C"));
        String colors = input(opts,"cell-colors",false);
        int top = FollowupSupport.integer(opts,"top",15,1,Integer.MAX_VALUE);
        double cex = FollowupSupport.number(opts,"cex",1);
        double width = FollowupSupport.number(opts,"plot-width",7), height = FollowupSupport.number(opts,"plot-height",6);
        if (cex <= 0 || width <= 0 || height <= 0) throw new IllegalArgumentException("Text scale and PDF dimensions must be positive");
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",600,1,86400);
        boolean legend = FollowupSupport.bool(opts,"legend",true), scale = FollowupSupport.bool(opts,"scale",false);
        String exe = opts.getOrDefault("rscript",System.getenv().getOrDefault("CCPLOTR_RSCRIPT","Rscript"));
        if (exe.contains("/") || exe.contains("\\")) exe = Path.of(exe).toAbsolutePath().normalize().toString();
        String library = opts.getOrDefault("library",System.getenv().getOrDefault("CCPLOTR_R_LIBRARY",""));
        if (!library.isBlank()) {
            Path p = Path.of(library).toAbsolutePath().normalize();
            if (!Files.isDirectory(p)) throw new NoSuchFileException("Provide the installed CCPlotR 0.99.3 library with --library");
            library = p.toString();
        }
        Map<String,String> hashes = new LinkedHashMap<>();
        for (String name : List.of(interactions,expression,colors))
            if (!name.isEmpty()) hashes.put(name,FollowupSupport.hash(Path.of(name)));
        Path worker = dir.resolve("original.R"), log = dir.resolve("original.log");
        try (var source = CcplotrOriginal.class.getResourceAsStream("/org/jlinalg/cli/ccplotr/original.R")) {
            if (source == null) throw new IOException("Reinstall OmicsMatic with its CCPlotR worker");
            Files.copy(source,worker);
        }
        var cmd = List.of(exe,"--vanilla",worker.toString(),"library",library,"interactions",interactions,
                "expression",expression,"colors",colors,"option",mode,"top",Integer.toString(top),
                "palette",opts.getOrDefault("palette","BuPu"),"cex",Double.toString(cex),
                "legend",Boolean.toString(legend),"scale",Boolean.toString(scale),
                "width",Double.toString(width),"height",Double.toString(height));
        Process proc;
        try {
            proc = new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException ex) {
            throw new VariantScoreAnalysis.Unavailable("Rscript could not start. Install R or set --rscript");
        }
        try {
            proc.getOutputStream().close();
            if (!proc.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("CCPlotR timed out. Increase --timeout-seconds");
        } finally {
            if (proc.isAlive()) {
                OwnedProcesses.descendants(proc).forEach(ProcessHandle::destroyForcibly);
                proc.destroyForcibly();
            }
            Files.deleteIfExists(worker);
        }
        String text;
        try (var lines = Files.lines(log)) { text = String.join(" ",lines.limit(40).toList()); }
        if (proc.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(text);
        if (proc.exitValue() != 0) throw new IOException("CCPlotR failed. " + text);
        var runtime = verify(dir,mode);
        if (!text.isBlank()) warnings.add("Original R runtime: " + text);
        for (var e : hashes.entrySet())
            if (!e.getValue().equals(FollowupSupport.hash(Path.of(e.getKey())))) throw new IOException("Input changed during plotting: " + e.getKey());
        manifest.put("input_sha256",hashes);
        manifest.put("original_runtime",runtime);
    }

    static Map<String,String> verify(Path dir,String mode) throws IOException {
        Path record = dir.resolve("runtime.tsv");
        if (!Files.isRegularFile(record)) throw new IOException("Original CCPlotR wrote no runtime.tsv");
        Map<String,String> info = new LinkedHashMap<>();
        try (var reader = Files.newBufferedReader(record)) {
            if (!"key\tvalue".equals(reader.readLine())) throw new IOException("Unexpected runtime.tsv header");
            for (String row; (row = reader.readLine()) != null;) {
                String[] f = row.split("\t",-1);
                if (f.length != 2 || info.putIfAbsent(f[0],f[1]) != null) throw new IOException("Invalid runtime.tsv");
            }
        }
        if (!"0.99.3".equals(info.get("CCPlotR")) || !mode.equals(info.get("option"))) throw new IOException("Unexpected CCPlotR edition or mode");
        long rows = Long.parseLong(info.get("link_rows")), n = Long.parseLong(info.get("input_rows"));
        if (rows < 1 || n < rows) throw new IOException("Incomplete original interaction selection");
        verifyTable(dir,"chords.tsv","rn\tcn\tvalue1\tvalue2\to1\to2\tx1\tx2",Long.parseLong(info.get("chord_rows")));
        verifyTable(dir,"sector-layout.tsv","sector\tminimum\tmaximum\tstart_degree\tend_degree",Long.parseLong(info.get("drawn_sectors")));
        String links = mode.equals("A") ? "source\ttarget\tcount" : "source\ttarget\tligand\treceptor\tscore\tsource_lig\ttarget_rec\tarrow_width";
        verifyTable(dir,"links.tsv",links,rows);
        if (!mode.equals("A")) {
            long sectors = Long.parseLong(info.get("sector_rows"));
            if (sectors < 1) throw new IOException("CCPlotR returned no sectors");
            String fields = "sector\tcell_type\tcell_color" + (mode.equals("C") ? "\tmean_exp\texpression_color" : "");
            verifyTable(dir,"sectors.tsv",fields,sectors);
        }
        if (mode.equals("C")) verifyTable(dir,"expression-breaks.tsv","expression_break",-1);
        Path plot = dir.resolve("plot.pdf");
        if (!Files.isRegularFile(plot) || Files.size(plot) < 64) throw new IOException("Missing original plot.pdf");
        try (var stream = Files.newInputStream(plot)) {
            if (!"%PDF-".equals(new String(stream.readNBytes(5),StandardCharsets.US_ASCII))) throw new IOException("Invalid original plot PDF");
        }
        return info;
    }

    private static void verifyTable(Path dir,String name,String header,long expected) throws IOException {
        Path path = dir.resolve(name);
        if (!Files.isRegularFile(path)) throw new IOException("Missing " + name);
        try (var reader = Files.newBufferedReader(path)) {
            if (!header.equals(reader.readLine())) throw new IOException("Unexpected columns in " + name);
            int columns = header.split("\t").length;
            long count = 0;
            for (String row; (row = reader.readLine()) != null;) {
                if (row.split("\t",-1).length != columns) throw new IOException("Incomplete row in " + name);
                count++;
            }
            if (count < 1 || (expected >= 0 && count != expected)) throw new IOException("Incomplete " + name);
        }
    }
}
