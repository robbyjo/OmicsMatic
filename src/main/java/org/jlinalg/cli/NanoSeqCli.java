/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class NanoSeqCli {
    private NanoSeqCli() {}

    static final String HELP = """
        nanoseq run-original --normal BAM --duplex BAM --reference FA [--snp-mask BED.GZ --noise-mask BED.GZ]
            [--threads N --jobs N --include CONTIGS --exclude CONTIGS --parameters TSV] --out NEW
        nanoseq tag-bundles-original | sample-bundles-original --bam FILE --out NEW
        nanoseq site-table-original --normal BAM --duplex BAM --reference FA --region CONTIG
            --begin N --end N [--snp-mask BED.GZ --noise-mask BED.GZ --base-quality N --mapq N] --out NEW
        nanoseq call-substitutions-original --sites sites.bed.gz [--parameters TSV] --out NEW
        nanoseq call-indels-original --sites sites.bed.gz --duplex BAM --normal BAM --reference FA
            [--parameters TSV] --out NEW
        nanoseq collect-calls --calls MANIFEST --out NEW
        nanoseq burden --variants variants.csv --contexts pyrvsmask.csv --burdens burdens.csv
            [--genome-contexts TSV] --out NEW
        nanoseq efficiency --duplex BAM --dedup BAM --reference-index FA.FAI [--panel BED] --out NEW
        Original commands use executables in --runtime-dir DIR, NANOSEQ_BIN or PATH.
        DSA coordinates are zero-based and include both endpoints. Alignments may be indexed BAM or CRAM.
        Site-table and calling commands accept a two-column TSV of original numeric switches and values.
        Whole-library --parameters uses three columns: stage, original numeric switch and value.
        The collection manifest contains one caller .var path per line, in partition order.
        See docs/literature/nanoseq/WORKFLOW.md for filters, indexed inputs and dependency instructions.
        """;

    private static Set<String> allowed(String op) {
        var keys = new HashSet<String>(Set.of("out"));
        keys.addAll(switch (op) {
            case "run-original" -> Set.of("normal","duplex","reference","snp-mask","noise-mask","threads","jobs",
                    "include","exclude","exclude-bed","genome-contexts","skip-bam-checks","call-types","parameters");
            case "tag-bundles-original" -> Set.of("bam");
            case "sample-bundles-original" -> Set.of("bam","min-reads");
            case "site-table-original" -> Set.of("normal","duplex","reference","region","begin","end","snp-mask",
                    "noise-mask","base-quality","mapq","parameters","skip-bam-checks");
            case "call-substitutions-original" -> Set.of("sites","parameters");
            case "call-indels-original" -> Set.of("sites","duplex","normal","reference","parameters");
            case "collect-calls" -> Set.of("calls");
            case "efficiency" -> Set.of("duplex","dedup","reference-index","panel");
            case "burden" -> Set.of("variants","contexts","burdens","genome-contexts");
            default -> throw new IllegalArgumentException("Unknown NanoSeq command " + op);
        });
        if (op.endsWith("-original")) keys.addAll(Set.of("runtime-dir","timeout-seconds"));
        return keys;
    }

    static Path input(Map<String,String> opts, String key) throws IOException {
        Path file = Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(file)) throw new NoSuchFileException("--" + key + " " + file);
        return file;
    }

    static void removeTree(Path root) throws IOException {
        if (!Files.exists(root, LinkOption.NOFOLLOW_LINKS)) return;
        Files.walkFileTree(root,new SimpleFileVisitor<>() {
            @Override public FileVisitResult visitFile(Path file, java.nio.file.attribute.BasicFileAttributes attrs) throws IOException {
                Files.delete(file); return FileVisitResult.CONTINUE;
            }
            @Override public FileVisitResult postVisitDirectory(Path dir, IOException error) throws IOException {
                if (error != null) throw error;
                Files.delete(dir); return FileVisitResult.CONTINUE;
            }
        });
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("help","--help","-h").contains(args[0]))) {
            out.print(HELP); return 0;
        }
        try {
            String op = args[0];
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed(op));
            int[] code = {0};
            FollowupSupport.externalTransaction(opts,"nanoseq-" + op,(stage,manifest) -> {
                Path products = Files.createDirectory(stage.resolve("products"));
                Path work = Files.createDirectory(stage.resolve("work"));
                var warnings = new ArrayList<String>();
                try {
                    Map<String,Object> result;
                    if (op.equals("burden") || op.equals("efficiency")) {
                        var hashes = new TreeMap<String,String>();
                        var keys = op.equals("burden") ? List.of("variants","contexts","burdens","genome-contexts")
                                : List.of("duplex","dedup","reference-index","panel");
                        for (String k : keys)
                            if (!(k.equals("genome-contexts") || k.equals("panel")) || opts.containsKey(k))
                                hashes.put(k,FollowupSupport.hash(input(opts,k)));
                        manifest.put("scientific_input_sha256",hashes);
                        result = op.equals("burden") ? NanoSeqNative.burden(opts,products) : NanoSeqNative.efficiency(opts,products);
                        for (var e : hashes.entrySet()) if (!FollowupSupport.hash(input(opts,e.getKey())).equals(e.getValue()))
                            throw new IOException("Input changed during analysis: " + e.getKey());
                    } else if (op.equals("collect-calls")) {
                        result = NanoSeqCollect.collect(input(opts,"calls"),products,manifest);
                    } else {
                        result = new NanoSeqOriginal(opts,stage,work,products,manifest).run(op);
                    }
                    manifest.put("analysis",result);
                    if (result.get("warnings") instanceof List<?> notes)
                        for (Object note : notes) warnings.add(note.toString());
                } catch (NoSuchFileException | NanoSeqOriginal.Missing e) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + e.getMessage() + ". Supply the missing input or install the listed dependencies, then retry in a new output directory.");
                } catch (Exception e) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + e.getMessage() + ". Check the scientific inputs, options, and available upstream logs, then retry in a new output directory.");
                } finally {
                    removeTree(work);
                }
                if (code[0] == 0) {
                    try (var list = Files.list(products)) {
                        for (Path file : list.toList()) Files.move(file,stage.resolve(file.getFileName()));
                    }
                }
                removeTree(products);
                String status = switch (code[0]) {
                    case 3 -> "skipped"; case 2 -> "failed";
                    default -> warnings.isEmpty() ? "completed" : "completed-with-warnings";
                };
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),
                        "# NanoSeq " + status + "\n\n" + String.join("\n\n",warnings) + "\n");
            });
            Path destination = Path.of(opts.get("out"));
            if (Files.exists(destination.resolve("WARNINGS.md"))) err.print(Files.readString(destination.resolve("WARNINGS.md")));
            if (code[0] == 0) out.println("Wrote NanoSeq results to " + destination);
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See nanoseq --help and use a fresh output directory.");
            return 2;
        }
    }
}
