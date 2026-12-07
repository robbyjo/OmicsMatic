/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class RareEffectCli {
    private RareEffectCli() {}
    static final String HELP = """
        rareeffect prepare --bfile PREFIX --groups FILE --gene GENE --out NEW
            [--samples NULL_OR_IID_TSV] [--mac-threshold 10] [--collapse-lof false --collapse-mis false --collapse-syn false]
        rareeffect score --bfile PREFIX --groups FILE --gene GENE --effects FILE --out NEW
            [--pheno CODE] [--exclude-variants IDS]
            Use ALT-first BED/BIM/FAM and group rows GENE var IDS and GENE anno ANNOTATIONS.
            Use a MarkerID/BETA table or choose --pheno for a public study table or ZIP.
        rareeffect summary --h2 RareEffect_h2.zip --effects RareEffect_effect_size.zip --out NEW
            Summarize both trait groups in the P141 deposit and check component totals.
        """ + RareEffectFit.HELP + RareEffectOriginal.HELP;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help","-h","help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        String op = args[0];
        String[] rest = Arrays.copyOfRange(args,1,args.length);
        if (op.equals("fit")) return RareEffectFit.run(args,out,err);
        if (op.equals("original") || op.equals("original-score")) return RareEffectOriginal.run(op,rest,out,err);
        try {
            Set<String> keys = switch (op) {
                case "prepare" -> Set.of("out","bfile","groups","gene","samples","mac-threshold","collapse-lof","collapse-mis","collapse-syn");
                case "score" -> Set.of("out","bfile","groups","gene","effects","pheno","exclude-variants");
                case "summary" -> Set.of("out","h2","effects");
                default -> throw new IllegalArgumentException("Unknown RareEffect operation " + op);
            };
            var opts = options(rest,keys);
            var warnings = new ArrayList<String>();
            int[] rc = {0};
            externalTransaction(opts,"rareeffect " + op,(dir,manifest) -> {
                Path products = Files.createDirectory(dir.resolve("products"));
                Map<String,String> hashes = new LinkedHashMap<>();
                manifest.put("input_sha256",hashes);
                try {
                    for (String name : List.of("groups","h2","effects","samples","exclude-variants"))
                        if (opts.containsKey(name)) hashes.put(name,hash(input(Path.of(required(opts,name)))));
                    if (op.equals("summary")) {
                        RareEffectReports.summarize(Path.of(required(opts,"h2")),Path.of(required(opts,"effects")),products,manifest,warnings);
                    } else {
                        for (String ext : List.of(".bed",".bim",".fam"))
                            hashes.put(ext.substring(1),hash(input(Path.of(required(opts,"bfile") + ext))));
                        RareEffectInputs.analyze(op,opts,products,manifest,warnings);
                    }
                } catch (NoSuchFileException absent) {
                    rc[0] = 3;
                    warnings.add("SKIP3. Missing input " + absent.getFile() + ". Restore this file and rerun with a new --out directory.");
                } catch (IOException | IllegalArgumentException invalid) {
                    rc[0] = 2;
                    warnings.add("FAIL2. " + invalid.getMessage() + ". Correct the inputs or options and rerun with a new --out directory.");
                }
                if (rc[0] == 0) try (var files = Files.list(products)) {
                    for (Path file : files.toList()) Files.move(file,dir.resolve(file.getFileName()));
                }
                removeTree(products);
                String state = rc[0] == 2 ? "failed" : rc[0] == 3 ? "skipped" : warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status",state);
                manifest.put("warnings",warnings);
                Files.writeString(dir.resolve("analysis-status.json"),"{\"status\":\"" + state + "\",\"exit_code\":" + rc[0] + "}\n");
                if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),"# RareEffect " + state + "\n\n" + String.join("\n\n",warnings) + "\n");
            });
            warnings.forEach(err::println);
            if (rc[0] == 0) out.println("Wrote RareEffect " + op + " results to " + opts.get("out"));
            return rc[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See rareeffect --help.");
            return 2;
        }
    }

    static Path input(Path path) throws IOException {
        if (!Files.exists(path)) throw new NoSuchFileException(path.toString());
        if (!Files.isRegularFile(path)) throw new IOException("Expected a regular file at " + path);
        return path;
    }
}
