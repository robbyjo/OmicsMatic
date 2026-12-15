/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;

final class CellrankCli {
    private CellrankCli() {}
    private static final String HELP = """
            cellrank cytotrace --input CELLS.h5ad --out NEW [--layer Ms --n-genes 200 --aggregation mean --use-raw false]
                Score developmental potential and pseudotime from gene detection and a prepared expression layer.
                Add --transition true to also produce a pseudotime-biased transition.mtx from --graph connectivities.
                Both cytotrace operations accept --threshold-scheme hard|soft, --frac-to-keep 0.3, --b 10 and --nu 0.5.
                Outputs cells.tsv and genes.tsv in AnnData axis order. Aggregation accepts mean, median, gmean or hmean.
            cellrank velocity --input CELLS.h5ad --out NEW [--xkey Ms --vkey velocity --attr layers --graph connectivities]
                Fit forward deterministic transition probabilities on the supplied outgoing neighbors.
                Select correlation, cosine or dot_product with --similarity. Omit --softmax-scale for the original median rule.
                Use --attr obsm for embedding vectors. Row and column order in transition.mtx is listed in cells.tsv.
            cellrank cytotrace-original or velocity-original --input CELLS.h5ad --out NEW [--python PATH]
                Run the installed CellRank package. Defaults to --expected-version 2.0.2. Supply --timeout SECONDS if needed.
                For cytotrace-original add --transition true to fit a pseudotime kernel and optionally set
                --threshold-scheme hard|soft, --frac-to-keep 0.3, --b 10 or --nu 0.5.
                For velocity-original use --model deterministic|stochastic|monte_carlo; sampling options are
                --n-samples 1000, --jobs 1 and --seed INTEGER.
            """;
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op=args[0];
            if (!Set.of("velocity","cytotrace","velocity-original","cytotrace-original").contains(op))
                throw new IOException("Unknown CellRank operation "+op);
            boolean original=op.endsWith("-original"), velocity=op.startsWith("velocity");
            Set<String> allowed=new HashSet<>(Set.of("out","input"));
            if (velocity) allowed.addAll(Set.of("attr","xkey","vkey","similarity","softmax-scale","graph"));
            else allowed.addAll(Set.of("layer","aggregation","n-genes","use-raw","graph","transition","threshold-scheme","frac-to-keep","b","nu"));
            if (original) {
                allowed.addAll(Set.of("python","expected-version","timeout","graph"));
                allowed.addAll(velocity ? Set.of("model","n-samples","jobs","seed")
                        : Set.of("transition","threshold-scheme","frac-to-keep","b","nu"));
            }
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("CellRank",op,opts,out,err,(dir,manifest,warnings)->{
                Path input=Path.of(FollowupSupport.required(opts,"input")).toAbsolutePath().normalize();
                if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Supply an existing prepared AnnData H5AD at "+input);
                var pin=AnalysisFileSupport.Pin.read(input);
                manifest.put("input_sha256",pin.sha256());
                try (var data=new CellrankData(input)) {
                    manifest.put("cells",data.cells.length);
                    manifest.put("genes",data.genes.length);
                    if (original) CellrankOriginal.run(velocity ? "velocity" : "cytotrace",data,opts,input,dir,manifest,warnings);
                    else if (velocity) CellrankVelocity.run(data,opts,dir,manifest,warnings);
                    else CellrankCytotrace.run(data,opts,dir,manifest,warnings);
                }
                pin.check();
            });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See cellrank --help.");
            return 2;
        }
    }
    static String key(String value) throws IOException {
        if (value.isBlank() || value.contains("/") || value.equals(".") || value.equals(".."))
            throw new IOException("Supply a single AnnData matrix key");
        return value;
    }
    static boolean bool(Map<String,String> opts,String key,boolean fallback) throws IOException {
        return switch(opts.getOrDefault(key,Boolean.toString(fallback))) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("Choose true or false for --"+key);
        };
    }
}
