/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.cli.VariantScoreAnalysis.Unavailable;
import static org.jlinalg.cli.FollowupSupport.*;

/** Prepare labelled RNA counts or call an explicitly supplied, licensed LoupeR installation. */
final class LoupeExport {
    private LoupeExport() {}
    private static final Set<String> INPUT = Set.of("matrix","features","barcodes","clusters","projections");
    private static final Set<String> RUNTIME = Set.of("rscript","timeout","out");
    static final String HELP = """
            loupe-tools prepare --matrix matrix.mtx --features features.tsv --barcodes barcodes.tsv
                [--clusters clusters.tsv] [--projections projections.tsv] [--rscript PATH] --out NEW
            loupe-tools export (--seurat trusted.rds | same matrix inputs as prepare)
                --licensed yes --rscript PATH --converter PATH [--timeout 3600] --out NEW
            prepare aligns by barcode. Optional Rscript uses Matrix to save loupe-inputs.rds.
            export requires your own LoupeR 1.1.4 package, licensed converter and eligible 10x data.
            Only supply trusted RDS files. No download, EULA acceptance or Cell Ranger execution.
            SKIP3. Supply prerequisites or skip. FAIL2. Check counts, labels and output location.
            Read WARNINGS.md, analysis-status.json and docs/literature/louper-export.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        boolean export = args[0].equals("export");
        try {
            var keys = new HashSet<>(INPUT);
            keys.addAll(RUNTIME);
            if (export) keys.addAll(Set.of("converter","licensed","seurat"));
            var opts = options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("loupe-tools",args[0],Map.of("out",required(opts,"out")),out,err,
                    (dir,meta,warnings) -> analyze(export,opts,dir,meta,warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check loupe-tools --help and use a new output directory.");
            return 2;
        }
    }

    private static Path pin(Map<String,String> opts, String name, Map<String,Pin> files, boolean executable)
            throws IOException {
        String value = opts.get(name);
        if (value == null || value.isBlank()) throw new Unavailable("Supply --" + name);
        Path file = Path.of(value).toAbsolutePath().normalize();
        if (!Files.isRegularFile(file) || !Files.isReadable(file) || (executable && !Files.isExecutable(file)))
            throw new Unavailable("Supply a readable " + (executable ? "executable " : "input ") + "at --" + name);
        var saved = Pin.read(file);
        files.put(name,saved);
        return saved.path();
    }

    private static void analyze(boolean export, Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws Exception {
        boolean seurat = opts.containsKey("seurat");
        if (seurat && INPUT.stream().anyMatch(opts::containsKey))
            throw new IOException("Choose a trusted Seurat RDS or matrix inputs, never both");
        if (export && !"yes".equals(opts.get("licensed")))
            throw new Unavailable("Skip export without your own licensed LoupeR 1.1.4 runtime and eligible 10x data. "
                    + "Only use --licensed yes when authorized. Permission cannot be granted by this option");
        var files = new LinkedHashMap<String,Pin>();
        Path converter = export ? pin(opts,"converter",files,true) : null;
        Path r = (export || opts.containsKey("rscript")) ? pin(opts,"rscript",files,true) : null;
        if (export && Files.isSameFile(r,converter)) throw new IOException("Supply distinct Rscript and converter executables");
        if (r == null && opts.containsKey("timeout")) throw new IOException("--timeout requires --rscript");
        int timeout = AnalysisFileSupport.positive(opts.getOrDefault("timeout","3600"),"timeout");
        meta.put("source",seurat ? "Seurat RDS" : "RNA Matrix Market");
        meta.put("export_requested",export);
        Path scratch = Files.createDirectory(dir.resolve("private"));
        Path prepared = export ? scratch : dir;
        Path object = null;
        if (seurat) {
            object = pin(opts,"seurat",files,false);
        } else {
            var barcodes = LoupeMatrix.prepare(pin(opts,"matrix",files,false),pin(opts,"features",files,false),
                    pin(opts,"barcodes",files,false),prepared,meta,warnings);
            LoupeAnnotations.prepare(opts.containsKey("clusters") ? pin(opts,"clusters",files,false) : null,
                    opts.containsKey("projections") ? pin(opts,"projections",files,false) : null,
                    barcodes,prepared,meta);
            warnings.add("Rows use feature IDs. Original gene names are retained in the prepared features.tsv. "
                    + "Verify the assay, cell labels, barcode eligibility and embedding before use.");
        }
        if (r != null) {
            LoupeExportRuntime.invoke(r,converter,object,prepared,scratch,dir,timeout,meta);
        }
        if (meta.get("runtime_warnings") instanceof Integer n && n > 0)
            warnings.add("R reported " + n + " warnings. Inspect inputs and installed versions privately before using "
                    + "the result. Raw R messages are withheld to protect private data.");
        for (var entry : files.entrySet()) {
            var input = entry.getValue();
            input.check();
            if (!input.sha256().equals(hash(input.path()))) throw new IOException("Input changed during processing");
            meta.put(entry.getKey()+"_sha256",input.sha256());
        }
        removeTree(scratch);
        if (export) {
            warnings.add("The upstream converter reported success and wrote a nonempty file. "
                    + "Verify atlas.cloupe in Loupe Browser before interpreting any clusters or projections. "
                    + "This integration has no independent licensed export validation.");
        } else {
            warnings.add("PREPARATION ONLY. No licensed export was requested or run. "
                    + "Keep these files private. Use export only with your own licensed 1.1.4 installation and eligible data.");
        }
    }
}
