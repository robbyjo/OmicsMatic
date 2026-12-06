/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** IntOGen v2023 weighted Schulze election and its unweighted Borda comparison. */
final class IntogenElection {
    private IntogenElection() {}

    static Map<String,Object> run(Map<String,String> options, Path out) throws IOException {
        var ballots = new LinkedHashMap<String, Map<String,Integer>>();
        var candidates = new TreeSet<String>();
        try (var table = IntogenTables.open(IntogenCli.file(options,"ballots"),List.of("METHOD","SYMBOL","RANK"))) {
            for (var row : table) {
                String method = row.get("METHOD"), gene = row.get("SYMBOL");
                if (!IntogenTables.METHODS.contains(method) || gene.isBlank())
                    throw new IOException("Invalid method or empty SYMBOL in the ballot: "+method);
                int rank = Integer.parseInt(row.get("RANK"));
                var votes = ballots.computeIfAbsent(method,k -> new LinkedHashMap<>());
                if (rank<1 || votes.putIfAbsent(gene,rank)!=null)
                    throw new IOException("Expected one positive rank per method and gene: "+method+" "+gene);
                candidates.add(gene);
            }
        }
        if (candidates.isEmpty()) throw new IOException("No methods nominated any candidates");
        var genes = new ArrayList<>(candidates);
        var weights = IntogenTables.weights(IntogenCli.file(options,"weights"));
        var rank = combinedRanks(genes,ballots,weights);
        var warnings = new ArrayList<String>();
        boolean hasCgc = options.containsKey("cgc");
        var cgc = hasCgc ? IntogenTables.symbols(IntogenCli.file(options,"cgc")) : Set.<String>of();
        if (!hasCgc) warnings.add("CGC membership is blank. Supply an authorized --cgc table to annotate the elected genes.");

        var borda = new HashMap<String,Long>();
        for (var ranks : ballots.values()) {
            // v2023 uses the constant 40 even when rankings were supplied at a different depth.
            ranks.forEach((gene,r) -> borda.merge(gene,39L-r,Long::sum));
        }
        var levels = new TreeSet<Long>(Comparator.reverseOrder());
        levels.addAll(borda.values());
        var bordaRank = new HashMap<Long,Integer>();
        for (var level : levels) bordaRank.put(level,bordaRank.size()+1);
        List<String> ordered = new ArrayList<>(genes);
        ordered.sort(Comparator.<String>comparingInt(rank::get).thenComparing(Comparator.naturalOrder()));

        try (var writer = Files.newBufferedWriter(out.resolve("ranking.tsv"))) {
            writer.write("SYMBOL\tRANKING\tCGC\tMedian_Ranking\tBest_Ranking\tTotal_Bidders\tHighest_Bidder\tAll_Bidders\tRANKING_BORDA\tSCORE_BORDA\n");
            for (String gene : ordered) {
                List<Integer> ranks = new ArrayList<>();
                List<String> voters = new ArrayList<>(), best = new ArrayList<>();
                ballots.forEach((method,votes) -> {
                    if (votes.containsKey(gene)) {ranks.add(votes.get(gene)); voters.add(method);}
                });
                int min = Collections.min(ranks);
                for (String method : voters) if (ballots.get(method).get(gene)==min) best.add(method);
                Collections.sort(best);
                Collections.sort(ranks);
                int n=ranks.size();
                double median=(ranks.get((n-1)/2).doubleValue()+ranks.get(n/2))/2;
                FollowupSupport.row(writer,new String[]{gene,rank.get(gene).toString(),
                        hasCgc?(cgc.contains(gene)?"True":"False"):"",Double.toString(median),
                        Integer.toString(min),Integer.toString(n),String.join(",",best),String.join(",",voters),
                        bordaRank.get(borda.get(gene)).toString(),borda.get(gene).toString()});
            }
        }
        return Map.of("candidates",genes.size(),"voters",ballots.size(),"warnings",warnings);
    }

    private static Map<String,Integer> combinedRanks(List<String> genes, Map<String,Map<String,Integer>> ballots,
                                                      double[] weights) throws IOException {
        int n=genes.size();
        var preferences=new double[n][n];
        for (var ballot : ballots.entrySet()) {
            double w=weights[IntogenTables.METHODS.indexOf(ballot.getKey())];
            if (!Double.isFinite(w)) throw new IOException("Nonfinite voter weight for "+ballot.getKey());
            var votes=ballot.getValue();
            for (int i=0;i<n;i++) {
                Integer vote=votes.get(genes.get(i));
                if (vote==null) continue;
                for (int j=0;j<n;j++) {
                    Integer other=votes.get(genes.get(j));
                    if (other==null || vote<other) preferences[i][j]+=w;
                }
            }
        }
        var paths=new double[n][n];
        for (int i=0;i<n;i++) for (int j=0;j<n;j++)
            if (preferences[i][j]>preferences[j][i]) paths[i][j]=preferences[i][j];
        for (int k=0;k<n;k++) for (int i=0;i<n;i++) {
            if (k==i) continue;
            for (int j=0;j<n;j++) if (i!=j && j!=k)
                paths[i][j]=Math.max(paths[i][j],Math.min(paths[i][k],paths[k][j]));
        }
        int[] losses=new int[n],freq=new int[n];
        for (int i=0;i<n;i++) {
            for (int j=0;j<n;j++) if (paths[i][j]<paths[j][i]) losses[i]++;
            freq[losses[i]]++;
        }
        int[] groups=new int[n];
        for (int loss=0,position=1;loss<n;loss++) {groups[loss]=position;position+=freq[loss];}
        var result=new HashMap<String,Integer>();
        for (int i=0;i<n;i++) result.put(genes.get(i),groups[losses[i]]);
        return result;
    }
}
