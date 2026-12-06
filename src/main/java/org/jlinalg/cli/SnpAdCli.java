/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class SnpAdCli {
    private SnpAdCli() {}

    static final String HELP = """
        snpAD v0.3.11 for diploid genotyping of ancient DNA
        """ + SnpAdNative.HELP + "\n" + SnpAdVcf.HELP + SnpAdOriginal.HELP;

    static Path file(Map<String,String> options, String key) throws IOException {
        Path path = Path.of(FollowupSupport.required(options,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new NoSuchFileException("--" + key + " " + path);
        return path;
    }

    private static Set<String> files(String op) {
        return switch (op) {
            case "filter-calls" -> Set.of("vcf","mappable-bed");
            case "heterozygosity" -> Set.of("vcf","regions-bed");
            case "call" -> SnpAdNative.inputs(op);
            default -> SnpAdOriginal.inputs(op);
        };
    }

    private static Set<String> options(String op) {
        var keys = new HashSet<>(switch (op) {
            case "filter-calls" -> Set.of("vcf","mappable-bed","depth-field","quality-field","min-depth","max-depth","min-quality");
            case "heterozygosity" -> files(op);
            case "call" -> SnpAdNative.options(op);
            default -> SnpAdOriginal.options(op);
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
            FollowupSupport.externalTransaction(opts,"snpad-" + op,(stage,manifest) -> {
                Path products = Files.createDirectory(stage.resolve("products"));
                var warnings = new LinkedHashSet<String>();
                try {
                    if (op.equals("fit-original") && "true".equals(opts.get("fast")) && "true".equals(opts.get("estimate-ref-bias")))
                        throw new IllegalArgumentException("Choose --fast or --estimate-ref-bias. The original bias fit bypasses fast fitting");
                    if (op.equals("call-original") && "true".equals(opts.get("gl")) && "true".equals(opts.get("pplog")))
                        warnings.add("The original GL mode writes likelihoods and integer posterior scores. Run a separate call with --pplog true and GL disabled for log posteriors.");
                    var inputs = hashes(op, opts);
                    manifest.put("scientific_input_sha256",inputs);
                    Map<String,Object> result = switch (op) {
                        case "filter-calls" -> SnpAdVcf.filter(opts,products);
                        case "heterozygosity" -> SnpAdVcf.heterozygosity(opts,products);
                        case "call" -> SnpAdNative.run(op,opts,products);
                        default -> SnpAdOriginal.run(op,opts,stage,products);
                    };
                    if (!inputs.equals(hashes(op,opts))) throw new IOException("An input changed during the analysis");
                    if (result.get("warnings") instanceof List<?> notes) notes.forEach(n -> warnings.add(n.toString()));
                    manifest.put("analysis",result);
                } catch (NoSuchFileException missing) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + missing.getMessage() + ". Supply the indicated input or install the dependency and retry in a new output directory.");
                } catch (Exception failure) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + failure.getMessage() + ". Check the input format, selected options and any runtime diagnostics before retrying in a new output directory.");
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
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),"# snpAD " + status + "\n\n" + String.join("\n\n",warnings) + "\n");
            });
            Path destination = Path.of(opts.get("out"));
            if (Files.exists(destination.resolve("WARNINGS.md"))) err.print(Files.readString(destination.resolve("WARNINGS.md")));
            if (code[0] == 0) out.println("Wrote snpAD " + op + " to " + destination);
            return code[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See snpad --help and select a new output directory.");
            return 2;
        }
    }
}
