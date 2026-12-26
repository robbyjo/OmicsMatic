/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

/** Single-cohort weight estimation from seven v2023 driver method tables. */
final class IntogenFit {
    private IntogenFit() {}
    static final String HELP = """
        intogen fit --cgc CENSUS.tsv --oncodriveclustl FILE --dndscv FILE --oncodrivefml FILE
            --hotmaps FILE --smregions FILE --cbase FILE --mutpanning FILE --out NEW
            [--top 40] [--stouffer yes|no] [--refine-python EXE [--rng-seed 1] [--timeout-seconds N]]
        Supply all seven gene-level tables plus a permitted census with a Gene Symbol column.
        Native Java estimates grid weights and ranks. Optional refinement requires the original
        v2023 combination environment. Default ballot depth 40, range 1..100. Both quality
        control and enrichment use at most 40 positions even with --top 100.
        Add --stouffer yes only with full OncodriveFML counts. Read WARNINGS.md first.
        """;

    // At n=7 NumPy's linear quartiles are halfway between indices 1/2 and 4/5.
    static double lowerFence(double[] input) {
        double[] a=input.clone();
        Arrays.sort(a);
        double q25=a[2]-(a[2]-a[1])*0.5;
        double q75=a[5]-(a[5]-a[4])*0.5;
        return Math.max(0, q25-1.5*(q75-q25));
    }

    private static void gridFile(Path file, IntogenGrid.Result grid) throws IOException {
        try (var writer = Files.newBufferedWriter(file)) {
            writer.write(String.join("\t",IntogenTables.METHODS)+"\tObjective_Function\n");
            for (double w:grid.weights()) writer.write(w+"\t");
            writer.write(grid.objective()+"\n");
        }
    }

    static Map<String,Object> run(Map<String,String> options,Path out,IntogenOriginal original) throws Exception {
        int depth=FollowupSupport.integer(options,"top",40,1,100);
        boolean stouffer=switch (options.getOrDefault("stouffer","no")) {
            case "yes" -> true;
            case "no" -> false;
            default -> throw new IOException("Choose --stouffer yes or no");
        };
        boolean refine=options.containsKey("refine-python");
        if (!refine && (options.containsKey("rng-seed") || options.containsKey("timeout-seconds")))
            throw new IOException("--rng-seed and --timeout-seconds require --refine-python");
        if (options.getOrDefault("cgc","").isBlank())
            throw new NoSuchFileException("Supply --cgc with the authorized census for this cohort");
        var census=IntogenTables.symbols(IntogenCli.file(options,"cgc"));
        if (census.isEmpty() || census.stream().anyMatch(s -> s.isBlank() || s.matches("(?s).*[\\t\\r\\n].*")))
            throw new IOException("Supply nonempty single-line Gene Symbol values in --cgc");
        var warnings=new ArrayList<String>();
        var t=IntogenFitTables.read(options,out,census,depth,warnings);
        double abs=lowerFence(t.absolute),rel=lowerFence(t.relative);
        boolean[] excluded=new boolean[7];
        var rejected=new ArrayList<String>();
        var methods=IntogenTables.METHODS;
        try (var w=Files.newBufferedWriter(out.resolve("method-qc.tsv"))) {
            w.write("METHOD\tROWS\tFINITE_P\tNOMINATED\tABSOLUTE\tRELATIVE\tLOWER_ABSOLUTE\tLOWER_RELATIVE\tEXCLUDED\n");
            for (int i=0;i<methods.size();i++) {
                String method=methods.get(i);
                excluded[i]=t.absolute[i]<=abs && t.relative[i]<=rel;
                if (excluded[i]) rejected.add(method);
                w.write(method+"\t"+t.rows[i]+"\t"+t.finite[i]+"\t"+t.ballots.get(method).size()
                        +"\t"+t.absolute[i]+"\t"+t.relative[i]+"\t"+abs+"\t"+rel+"\t"+excluded[i]+"\n");
            }
        }
        var grid=IntogenGrid.fit(t.ballots,census,excluded);
        Path gridPath=out.resolve("grid.tsv"),weights=out.resolve("weights.tsv");
        gridFile(gridPath,grid);
        if (refine) original.refine(census);
        else {
            Files.copy(gridPath,weights);
            warnings.add("GRID ONLY. Supply --refine-python with the original IntOGen v2023 environment for basin hopping and SLSQP.");
        }
        if (grid.tied()>1)
            warnings.add(grid.tied()+" grid candidates tied for the best objective. The first in v2023 traversal order was selected for the grid.");
        if (depth!=40)
            warnings.add("CUSTOM DEPTH. The ballot cutoff is "+depth+". Quality and objective depths remain 40. Confirm the historical study settings.");
        if (!rejected.isEmpty()) warnings.add("QC excluded "+String.join(", ",rejected)
                +" from weight fitting. The final election includes all original ballots, including zero-weight nominations.");
        warnings.add("This analysis starts from supplied method results. Verify census permission, gene coverage and source versions before interpretation.");
        var args=new HashMap<String,String>();
        args.put("cgc",options.get("cgc"));
        args.put("weights",weights.toString());
        args.put("ballots",out.resolve("ballots.tsv").toString());
        var result=new LinkedHashMap<String,Object>();
        result.put("release","v2023");
        result.put("upstream_commit",IntogenSource.COMMIT);
        result.put("ballot_depth",depth);
        result.put("grid_candidates",grid.evaluated());
        result.put("grid_optima",grid.tied());
        result.put("grid_objective",grid.objective());
        result.put("excluded_methods",rejected);
        result.put("original_refinement_requested",refine);
        result.put("election",IntogenElection.run(args,out));
        if (stouffer) {
            args.put("pvalues",out.resolve("pvalues.tsv").toString());
            args.put("fml",options.get("oncodrivefml"));
            var combined=IntogenStouffer.run(args,out);
            result.put("stouffer",combined);
            if (combined.get("warnings") instanceof List<?> notes) for (Object note:notes) warnings.add(note.toString());
        }
        result.put("warnings",warnings);
        return result;
    }
}
