/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class FineStructureCli {
    private FineStructureCli() {}

    static final String HELP = """
        fineSTRUCTURE human haplotype painting and clustering
        finestructure paint-original --phase FILE --ids FILE (--recomb FILE | --unlinked true)
            [--ne X --mutation X --em-iterations N --estimate-ne true --estimate-mutation true]
            [--haploid true --samples N --region-size X --seed N] RUNTIME --out NEW
        finestructure combine-original --paintings LIST [--ids FILE] RUNTIME --out NEW
        finestructure mcmc-original --counts FILE [--initial-state FILE] [--burnin N --iterations N --thin N]
            [--seed N --cfactor X] RUNTIME --out NEW
        finestructure tree-original --counts FILE --mcmc FILE [--iterations N --comparisons N]
            [--seed N --cfactor X] RUNTIME --out NEW
        finestructure extract-original --release 0.0.2 --counts FILE --state XML
            --extract coincidence|copying [--runtime-dir DIR --timeout-seconds N] --out NEW
        RUNTIME: --release 4.0.1|4.1.1 [--runtime-dir DIR] [--timeout-seconds N]
        Standalone paint-original: --release chromopainterv2 [--populations FILE --recipient-first N --recipient-last N].
        The original standalone painter seeds from the clock. Standalone combine-original uses --release chromocombine-0.0.4.
        Release 0.0.2 also supports mcmc-original and tree-original via its standalone finestructure executable.
        The separately installed original 4.x fs executable supplies cp, combine and fs.
        Paint uses the bundled ChromoPainter in all-against-all mode. LIST contains one painting
        prefix per line, relative to the list file. Use combined labeled counts for clustering.
        finestructure coincidence --mcmc FILE --counts FILE --out NEW
        finestructure copying-matrix --state FILE --counts FILE [--record N] --out NEW
        finestructure clade-counts --tree NEWICK --counts leaf_population_counts.tsv [--focus POPULATIONS] --out NEW
        finestructure calibration-factor --paintings LIST --out NEW
        See docs/literature/finestructure/ADAPTER.md for formats and original runtime prerequisites.
        """;

    static Set<String> options(String name) {
        var result = new HashSet<>(Set.of("out", "release", "runtime-dir", "timeout-seconds"));
        List<String> additions = switch (name) {
            case "extract-original" -> List.of("counts","state","extract");
            case "paint-original" -> List.of("phase", "ids", "recomb", "unlinked", "ne", "mutation",
                "em-iterations", "estimate-ne", "estimate-mutation", "haploid", "samples", "region-size", "seed",
                "populations", "recipient-first", "recipient-last");
            case "combine-original" -> List.of("paintings", "ids");
            case "mcmc-original" -> List.of("counts", "initial-state", "burnin", "iterations", "thin", "seed", "cfactor");
            case "tree-original" -> List.of("counts", "mcmc", "iterations", "comparisons", "seed", "cfactor");
            default -> throw new IllegalArgumentException("Unknown fineSTRUCTURE operation " + name);
        };
        result.addAll(additions);
        return result;
    }

    static void validate(String op, Map<String,String> opts) {
        String release = FollowupSupport.required(opts,"release");
        if (op.equals("extract-original")) {
            if (!release.equals("0.0.2")) throw new IllegalArgumentException("Historical extraction requires release 0.0.2");
            if (!Set.of("coincidence","copying").contains(FollowupSupport.required(opts,"extract")))
                throw new IllegalArgumentException("Select --extract coincidence or copying");
        } else if (release.equals(FineStructureStandaloneRuntime.PAINTER)) {
            if (!op.equals("paint-original")) throw new IllegalArgumentException("Standalone ChromoPainterv2 supports only paint-original");
            if (opts.containsKey("seed")) throw new IllegalArgumentException("Standalone ChromoPainterv2 seeds from the clock and has no seed switch. Use --samples 0 for expected copying matrices without sampled donor paths");
        } else if (release.equals(FineStructureStandaloneRuntime.COMBINER)) {
            if (!op.equals("combine-original")) throw new IllegalArgumentException("Standalone ChromoCombine supports only combine-original");
            if (opts.containsKey("ids")) throw new IllegalArgumentException("ChromoCombine 0.0.4 reads the headers from the original painting matrices and has no --ids flag");
        } else if (!Set.of("4.0.1", "4.1.1").contains(release) &&
                !(release.equals("0.0.2") && (op.equals("mcmc-original") || op.equals("tree-original"))))
            throw new IllegalArgumentException("Select the original fineSTRUCTURE release 4.0.1 or 4.1.1");
        List<String> required = switch (op) {
            case "extract-original" -> List.of("counts","state");
            case "paint-original" -> List.of("phase","ids");
            case "combine-original" -> List.of("paintings");
            case "mcmc-original" -> List.of("counts");
            case "tree-original" -> List.of("counts","mcmc");
            default -> throw new IllegalArgumentException("Unknown fineSTRUCTURE method " + op);
        };
        for (String key : required) FollowupSupport.required(opts,key);
        for (String key : List.of("unlinked","haploid","estimate-ne","estimate-mutation"))
            if (opts.containsKey(key)) FollowupSupport.bool(opts,key,false);
        for (String key : List.of("timeout-seconds","seed","thin","comparisons"))
            if (opts.containsKey(key)) FollowupSupport.integer(opts,key,1,1,Integer.MAX_VALUE);
        for (String key : List.of("samples","burnin","em-iterations","iterations")) {
            if (opts.containsKey(key)) {
                int min = key.equals("iterations") && op.equals("mcmc-original") ? 1 : 0;
                FollowupSupport.integer(opts,key,min,min,Integer.MAX_VALUE);
            }
        }
        for (String key : List.of("ne","mutation","region-size","cfactor")) {
            if (!opts.containsKey(key)) continue;
            double value = FollowupSupport.number(opts,key,0);
            if (!Double.isFinite(value) || value < 0 || value == 0 && !key.equals("mutation") ||
                key.equals("mutation") && value > 1 || key.equals("region-size") && value < 1)
                throw new IllegalArgumentException("Invalid " + key + " value");
        }
        if (op.equals("paint-original")) {
            if (opts.containsKey("populations") || opts.containsKey("recipient-first") || opts.containsKey("recipient-last")) {
                if (!release.equals(FineStructureStandaloneRuntime.PAINTER))
                    throw new IllegalArgumentException("Donor populations and recipient subranges are available for standalone ChromoPainterv2");
                int first = FollowupSupport.integer(opts,"recipient-first",0,0,Integer.MAX_VALUE);
                int last = FollowupSupport.integer(opts,"recipient-last",0,0,Integer.MAX_VALUE);
                if (last < first) throw new IllegalArgumentException("The last recipient precedes the first recipient");
            }
            boolean unlinked = FollowupSupport.bool(opts,"unlinked",false);
            if (unlinked == opts.containsKey("recomb"))
                throw new IllegalArgumentException("Choose a recombination map or explicit --unlinked true");
            boolean estimateNe = FollowupSupport.bool(opts,"estimate-ne",false);
            boolean estimateMutation = FollowupSupport.bool(opts,"estimate-mutation",false);
            int em = FollowupSupport.integer(opts,"em-iterations",0,0,Integer.MAX_VALUE);
            if ((em > 0) != (estimateNe || estimateMutation))
                throw new IllegalArgumentException("Choose --em-iterations and the parameter(s) to estimate together");
            if (unlinked && (estimateNe || opts.containsKey("ne")))
                throw new IllegalArgumentException("Recombination scaling requires linked painting with --recomb");
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("help","--help","-h").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        if (Set.of("coincidence","copying-matrix","clade-counts","calibration-factor").contains(args[0]))
            return FineStructureNativeCli.run(args,out,err);
        try {
            String name = args[0];
            Map<String,String> opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),options(name));
            int[] exit = {0};
            FollowupSupport.externalTransaction(opts,"finestructure-" + name,(stage,manifest) -> {
                var warnings = new ArrayList<String>();
                var published = new ArrayList<Path>();
                Path products = Files.createDirectory(stage.resolve("products"));
                try {
                    validate(name,opts);
                    var run = FineStructureOriginal.prepare(name,opts);
                    var snapshot = run.hashes();
                    manifest.put("input_sha256",snapshot);
                    var result = run.execute(stage,products,warnings);
                    if (!snapshot.equals(run.hashes())) throw new IOException("Scientific inputs changed during execution");
                    manifest.put("analysis",result);
                    try (var generated = Files.list(products)) {
                        for (Path file : generated.toList())
                            published.add(Files.move(file,stage.resolve(file.getFileName())));
                    }
                } catch (NoSuchFileException missing) {
                    exit[0] = 3;
                    warnings.add("SKIP3. " + missing.getMessage()
                        + ". Supply the indicated scientific input or your authorized original installation. See docs/literature/finestructure/ADAPTER.md.");
                } catch (Exception failure) {
                    exit[0] = 2;
                    warnings.add("FAIL2. " + failure.getMessage() + ". Inspect runtime.log and rerun in a new output directory.");
                } finally {
                    if (exit[0] != 0) for (Path p : published) Files.deleteIfExists(p);
                    FollowupSupport.removeTree(products);
                }
                String status = exit[0] == 3 ? "skipped" : exit[0] == 2 ? "failed"
                    : warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status",status);
                Files.writeString(stage.resolve("analysis-status.json"),new Gson().toJson(Map.of("status",status,"exit_code",exit[0]))+"\n");
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"),
                    "# fineSTRUCTURE " + status + "\n\n" + String.join("\n\n",warnings)+"\n");
            });
            Path warning = Path.of(opts.get("out"),"WARNINGS.md");
            if (Files.isRegularFile(warning)) err.print(Files.readString(warning));
            if (exit[0] == 0) out.println("Wrote original fineSTRUCTURE output to " + opts.get("out"));
            return exit[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See finestructure --help.");
            return 2;
        }
    }
}
