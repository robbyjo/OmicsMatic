/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class AmpliconSeqCli {
    private AmpliconSeqCli() {}

    static final String HELP = """
        CRUK Cambridge Institute ampliconseq for targeted sequencing
        ampliconseq group-targets --amplicons PANEL.csv|tsv --reference-index FASTA.fai --out NEW
        ampliconseq run-original --samples SHEET --amplicons PANEL --reference FASTA --source DIR
            [--nextflow EXE] [--bam-dir DIR] [--settings FILE] [--min-af FRACTION]
            [--variant-caller vardict|haplotypecaller|mutect2] [--backend local|docker|singularity|userspace]
            [--runtime-dir DIR] [--python EXE] [--timeout-seconds N] --out NEW
        ampliconseq fit-noise-original --pileup-counts TSV --source DIR [--variants TSV] [--rscript EXE]
            [--minimum-depth 100] [--exclude-highest-fraction 0.1] [--maximum-allele-fraction 0.03]
            [--minimum-number-for-fitting 10] [--chunk-size 500000] [--read-chunk-size 100000]
            [--python EXE] [--timeout-seconds N] --out NEW
        """ + AmpliconSeqNative.HELP;

    static Path file(Map<String,String> options, String key) throws IOException {
        Path path = Path.of(FollowupSupport.required(options,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new NoSuchFileException("--" + key + " " + path);
        return path;
    }

    private static Set<String> files(String op) {
        return switch (op) {
            case "group-targets" -> Set.of("amplicons","reference-index");
            case "run-original" -> AmpliconSeqOriginal.RUN_FILES;
            case "fit-noise-original" -> AmpliconSeqOriginal.FIT_FILES;
            default -> AmpliconSeqNative.inputs(op);
        };
    }

    private static Set<String> options(String op) {
        var keys = new HashSet<>(switch (op) {
            case "run-original" -> AmpliconSeqOriginal.RUN_OPTIONS;
            case "fit-noise-original" -> AmpliconSeqOriginal.FIT_OPTIONS;
            case "group-targets" -> files(op);
            default -> {
                var nativeOptions = AmpliconSeqNative.options(op);
                if (nativeOptions.isEmpty()) throw new IllegalArgumentException("Unknown ampliconseq operation " + op);
                yield nativeOptions;
            }
        });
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
            FollowupSupport.externalTransaction(opts,"ampliconseq-" + op,(stage,manifest) -> {
                Path products = Files.createDirectory(stage.resolve("products"));
                var warnings = new LinkedHashSet<String>();
                try {
                    var inputs = hashes(op, opts);
                    manifest.put("scientific_input_sha256",inputs);
                    Map<String,Object> result = switch (op) {
                        case "group-targets" -> AmpliconSeqPanel.group(file(opts,"amplicons"),file(opts,"reference-index"),products);
                        case "run-original","fit-noise-original" -> AmpliconSeqOriginal.run(op,opts,stage,products);
                        default -> AmpliconSeqNative.run(op,opts,products);
                    };
                    if (!inputs.equals(hashes(op,opts))) throw new IOException("An input changed during the analysis");
                    if (result.get("warnings") instanceof List<?> notes) notes.forEach(n -> warnings.add(n.toString()));
                    manifest.put("analysis",result);
                } catch (NoSuchFileException missing) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + missing.getMessage() + ". Supply the indicated input or install the dependency and retry in a new output directory.");
                } catch (Exception failure) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + failure.getMessage() + ". Check the panel, reference, input tables and runtime diagnostics before retrying in a new output directory.");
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
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# CRUK ampliconseq " + status + "\n\n" + String.join("\n\n",warnings) + "\n");
            });
            Path destination = Path.of(opts.get("out"));
            if (Files.exists(destination.resolve("WARNINGS.md"))) err.print(Files.readString(destination.resolve("WARNINGS.md")));
            if (code[0] == 0) out.println("Wrote CRUK ampliconseq " + op + " to " + destination);
            return code[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See ampliconseq --help and select a new output directory.");
            return 2;
        }
    }
}
