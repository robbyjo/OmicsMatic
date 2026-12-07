/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class CibersortxCli {
    private CibersortxCli() {}

    static final String HELP = CibersortxFractions.HELP + "\n" + CibersortxNative.HELP + "\n" + CibersortxOriginal.HELP;

    private static Set<String> keys(String op, boolean inputs) {
        return switch (op) {
            case "fractions" -> inputs ? CibersortxFractions.inputs() : CibersortxFractions.options();
            case "prepare-reference", "summarize-fractions" -> inputs ? CibersortxNative.inputs(op) : CibersortxNative.options(op);
            case "signature-original", "fractions-original" -> inputs ? CibersortxOriginal.inputs(op) : CibersortxOriginal.options(op);
            default -> throw new IllegalArgumentException("Unknown cibersortx operation " + op);
        };
    }

    private static Map<String,String> hashes(Map<String,String> opts, Set<String> keys) throws IOException {
        var hashes = new TreeMap<String,String>();
        for (String key : keys) if (opts.containsKey(key)) {
            Path path = Path.of(opts.get(key));
            if (!Files.isRegularFile(path)) throw new NoSuchFileException("--" + key + " " + path);
            hashes.put(key,FollowupSupport.hash(path));
        }
        return hashes;
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("help","-h","--help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            var allowed = new HashSet<>(keys(op,false));
            allowed.add("out");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            int[] code = {0};
            FollowupSupport.externalTransaction(opts,"cibersortx-" + op,(stage,manifest) -> {
                Path products = Files.createDirectory(stage.resolve("products"));
                var warnings = new ArrayList<String>();
                try {
                    var inputs = keys(op,true);
                    var inputHashes = hashes(opts,inputs);
                    manifest.put("scientific_input_sha256",inputHashes);
                    var result = switch (op) {
                        case "fractions" -> CibersortxFractions.run(opts,products);
                        case "signature-original", "fractions-original" -> CibersortxOriginal.run(op,opts,products);
                        default -> CibersortxNative.run(op,opts,products);
                    };
                    if (!inputHashes.equals(hashes(opts,inputs))) throw new IOException("An input changed during analysis");
                    if (result.get("warnings") instanceof List<?> notes) notes.forEach(n -> warnings.add(n.toString()));
                    manifest.put("analysis",result);
                    try (var files = Files.list(products)) {
                        for (Path file : files.toList()) Files.move(file,stage.resolve(file.getFileName()));
                    }
                } catch (NoSuchFileException missing) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + missing.getMessage() + ". Supply the indicated input or runtime and retry in a new output directory.");
                } catch (Exception failure) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + failure.getMessage() + ". Check the inputs and settings before retrying in a new output directory.");
                } finally {
                    FollowupSupport.removeTree(products);
                }
                String status = switch (code[0]) { case 3 -> "skipped"; case 2 -> "failed";
                    default -> warnings.isEmpty() ? "completed" : "completed-with-warnings"; };
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),"{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# CIBERSORTx " + status + "\n\n" + String.join("\n\n",warnings) + "\n");
            });
            Path destination = Path.of(opts.get("out"));
            if (Files.exists(destination.resolve("WARNINGS.md"))) err.print(Files.readString(destination.resolve("WARNINGS.md")));
            if (code[0] == 0) out.println("Wrote cibersortx " + op + " to " + destination);
            return code[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See cibersortx --help and choose a new output directory.");
            return 2;
        }
    }
}
