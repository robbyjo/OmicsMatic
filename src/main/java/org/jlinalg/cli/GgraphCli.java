/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class GgraphCli {
    private GgraphCli() {}

    static final String HELP = """
        ggraph network layouts, edge geometry and graphics
        """ + GgraphNative.HELP + "\n" + GgraphGradient.HELP + GgraphRegulatory.HELP + GgraphOriginal.HELP;

    static Path file(Map<String,String> options, String key) throws IOException {
        Path path = Path.of(FollowupSupport.required(options,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new NoSuchFileException("--" + key + " " + path);
        return path;
    }

    private static Set<String> files(String op) {
        return switch (op) {
            case "render-original" -> Set.of("nodes","edges","coordinates");
            case "gradient" -> Set.of("table");
            case "style-regulatory" -> Set.of("interactions","differential","regulators");
            default -> GgraphNative.inputs(op);
        };
    }

    private static Set<String> options(String op) {
        var keys = new HashSet<>(switch (op) {
            case "render-original" -> GgraphOriginal.OPTIONS;
            case "gradient" -> GgraphGradient.OPTIONS;
            case "style-regulatory" -> GgraphRegulatory.OPTIONS;
            case "edge-paths","layout" -> GgraphNative.options(op);
            default -> throw new IllegalArgumentException("Unknown ggraph operation " + op);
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
            FollowupSupport.externalTransaction(opts,"ggraph-" + op,(stage,manifest) -> {
                Path products = Files.createDirectory(stage.resolve("products"));
                var warnings = new LinkedHashSet<String>();
                try {
                    var inputs = hashes(op, opts);
                    manifest.put("scientific_input_sha256",inputs);
                    Map<String,Object> result = switch (op) {
                        case "gradient" -> GgraphGradient.run(opts,products);
                        case "style-regulatory" -> GgraphRegulatory.run(opts,products);
                        case "render-original" -> GgraphOriginal.run(opts,stage,products);
                        default -> GgraphNative.run(op,opts,products);
                    };
                    if (!inputs.equals(hashes(op,opts))) throw new IOException("An input changed during the analysis");
                    if (result.get("warnings") instanceof List<?> notes) notes.forEach(n -> warnings.add(n.toString()));
                    manifest.put("analysis",result);
                } catch (NoSuchFileException missing) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + missing.getMessage() + ". Supply the indicated input or install the dependency and retry in a new output directory.");
                } catch (Exception failure) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + failure.getMessage() + ". Check the input tables, graph identifiers, aesthetic mappings and runtime diagnostics before retrying in a new output directory.");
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
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# ggraph " + status + "\n\n" + String.join("\n\n",warnings) + "\n");
            });
            Path destination = Path.of(opts.get("out"));
            if (Files.exists(destination.resolve("WARNINGS.md"))) err.print(Files.readString(destination.resolve("WARNINGS.md")));
            if (code[0] == 0) out.println("Wrote ggraph " + op + " to " + destination);
            return code[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See ggraph --help and select a new output directory.");
            return 2;
        }
    }
}
