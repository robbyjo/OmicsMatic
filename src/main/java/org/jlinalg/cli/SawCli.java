/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class SawCli {
    private SawCli() {}

    static final String HELP = """
        Stereo-seq Analysis Workflow
        saw cell-summary (--h5ad FILE | --gef CELLBIN.gef) --out NEW
            [--matrix X|layers/NAME|raw/X] [--spatial-key NAME | --x-column NAME --y-column NAME]
            [--export-matrix true|false]
        saw map-count-original --read1 FILE --read2 FILE --mask CHIP.h5 --index STAR_DIR --annotation GTF --chip CHIP
            [--species mouse --threads N --rrna-remove true|false] --runtime-dir DIR --out NEW
        Mapping accepts one paired-end Q40 lane (25-base CID and 10-base UMI on R1, cDNA on R2).
        For multi-lane chips use the vendor joint count of the lane BAMs. Use the vendor split-mask branch for Q4.
        saw count-original --bam FILE --annotation GTF --chip CHIP [--threads N] --runtime-dir DIR --out NEW
        saw bin-original --input GEM_OR_BGEF --bins 1,5,10,20,50,100,150,200 [--threads N] --runtime-dir DIR --out NEW
        saw register-original --tiles MICROSCOPE_TILE_TAR_GZ --ipr IMAGE_QC_IPR --input EXPRESSION_BGEF
            [--threads N] --runtime-dir DIR --out NEW
        saw segment-original --image REGISTERED_TIF [--threads N] --runtime-dir DIR --out NEW
        saw cells-original --input RAW_BGEF --cell-mask REGISTERED_TIF [--threads N --adjust true|false] --runtime-dir DIR --out NEW
        saw tissue-original --input RAW_BGEF --chip CHIP [--dnb BARCODE_READ_COUNTS --tissue-mask REGISTERED_TIF]
            [--threads N --bins LIST] --runtime-dir DIR --out NEW
        Upstream operations accept --release 7.0.1|7.0.0, --python EXE, and --timeout-seconds N.
        """ + SawNative.HELP;

    static Path file(Map<String,String> options, String key) throws IOException {
        Path path = Path.of(FollowupSupport.required(options,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new NoSuchFileException("--" + key + " " + path);
        return path;
    }

    private static Set<String> files(String op) {
        if (op.equals("cell-summary")) return Set.of("h5ad","gef");
        if (op.endsWith("-original")) return SawOriginal.files(op);
        return SawNative.inputs(op);
    }

    private static Set<String> options(String op) {
        Set<String> operationOptions = switch (op) {
            case "cell-summary" -> Set.of("h5ad","gef","matrix","spatial-key","x-column","y-column","export-matrix");
            default -> op.endsWith("-original") ? SawOriginal.options(op) : SawNative.options(op);
        };
        if (operationOptions.isEmpty()) throw new IllegalArgumentException("Unknown SAW operation " + op);
        var keys = new HashSet<>(operationOptions);
        keys.add("out");
        return keys;
    }

    private static Map<String,String> hashes(String op, Map<String,String> opts) throws IOException {
        var hashes = new TreeMap<String,String>();
        for (String key : files(op)) {
            if (opts.containsKey(key)) hashes.put(key,FollowupSupport.hash(file(opts,key)));
        }
        return hashes;
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("--help","-h","help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),options(op));
            int[] code = {0};
            FollowupSupport.externalTransaction(opts,"saw-" + op,(stage,manifest) -> {
                Path products = Files.createDirectory(stage.resolve("products"));
                var warnings = new LinkedHashSet<String>();
                try {
                    var inputs = hashes(op, opts);
                    manifest.put("scientific_input_sha256",inputs);
                    Map<String,Object> result = switch (op) {
                        case "cell-summary" -> SawCellSummary.run(opts,products);
                        default -> op.endsWith("-original") ? SawOriginal.run(op,opts,stage,products)
                            : SawNative.run(op,opts,products);
                    };
                    if (!inputs.equals(hashes(op,opts))) throw new IOException("An input changed during the analysis");
                    if (result.get("warnings") instanceof List<?> notes) notes.forEach(n -> warnings.add(n.toString()));
                    manifest.put("analysis",result);
                } catch (NoSuchFileException missing) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + missing.getMessage() + ". Supply the indicated input or install the dependency and retry in a new output directory.");
                } catch (Exception failure) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + failure.getMessage() + ". Check the input format, counts, coordinates and runtime diagnostics before retrying in a new output directory.");
                }
                if (code[0] == 0) {
                    try (var paths = Files.list(products)) {
                        for (Path p : paths.toList()) Files.move(p,stage.resolve(p.getFileName()));
                    }
                }
                FollowupSupport.removeTree(products);
                String status = switch (code[0]) {case 3 -> "skipped"; case 2 -> "failed";
                    default -> warnings.isEmpty() ? "completed" : "completed-with-warnings";};
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),"{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# Stereo-seq Analysis Workflow " + status + "\n\n" + String.join("\n\n",warnings) + "\n");
            });
            Path destination = Path.of(opts.get("out"));
            if (Files.exists(destination.resolve("WARNINGS.md"))) err.print(Files.readString(destination.resolve("WARNINGS.md")));
            if (code[0] == 0) out.println("Wrote Stereo-seq Analysis Workflow " + op + " to " + destination);
            return code[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See saw --help and select a new output directory.");
            return 2;
        }
    }
}
