/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.jlinalg.singlecell.SpyrrowCommunication.Database;
import org.jlinalg.singlecell.SpyrrowCommunication.Interaction;
import org.jlinalg.singlecell.SpyrrowCommunication.Mapping;

/** The six column blocks returned by commu.basic.cal_cell_communication. */
final class SpyrrowScoreLayout {
    final List<Interaction> interactions;
    final List<Mapping> ledger;
    final List<String> ligands;
    final List<String> receptors;
    final List<String> columns;
    final List<String> duplicateGenes;
    private final int[] ligandIndex;
    private final int[] receptorIndex;
    private final int al, ar, bl, br;

    SpyrrowScoreLayout(List<String> genes, Database database, SpyrrowSourceSemantics.HashProfile profile) {
        var firstColumn = new HashMap<String, Integer>();
        var duplicates = new ArrayList<String>();
        for (int j = 0; j < genes.size(); j++) {
            String gene = genes.get(j);
            SpyrrowCommunication.gene(gene);
            if (firstColumn.putIfAbsent(gene, j) != null) duplicates.add(gene);
        }
        duplicateGenes = List.copyOf(duplicates);
        var selected = new LinkedHashMap<String, Interaction>();
        var mappings = new ArrayList<Mapping>();
        int shared = Math.min(database.ligands().size(), database.receptors().size());
        for (int i = 0; i < shared; i++) {
            String ligand = database.ligands().get(i);
            String receptor = database.receptors().get(i);
            SpyrrowCommunication.gene(ligand);
            SpyrrowCommunication.gene(receptor);
            String key = ligand + ":" + receptor;
            Integer l = firstColumn.get(ligand), r = firstColumn.get(receptor);
            String disposition = "source-skips-unmapped-gene";
            if (l != null && r != null) {
                var old = selected.put(key, new Interaction(key, ligand, receptor, l, r));
                disposition = old == null ? "source-first-key" : "source-overwrites-duplicate-key-retains-first-position";
            }
            mappings.add(new Mapping(i, ligand, receptor, disposition, key));
        }
        interactions = List.copyOf(selected.values());
        ledger = List.copyOf(mappings);
        ligands = SpyrrowSourceSemantics.setOrder(interactions.stream().map(Interaction::ligand).toList(), profile);
        receptors = SpyrrowSourceSemantics.setOrder(interactions.stream().map(Interaction::receptor).toList(), profile);

        int n = interactions.size();
        al = 2 * n;
        ar = al + ligands.size();
        bl = ar + receptors.size();
        br = bl + ligands.size();
        var names = new ArrayList<String>(br + receptors.size());
        for (String suffix : List.of("_a2b", "_b2a")) {
            for (var interaction : interactions) names.add(interaction.key() + suffix);
        }
        for (String ligand : ligands) names.add(ligand + "_al");
        for (String receptor : receptors) names.add(receptor + "_ar");
        for (String ligand : ligands) names.add(ligand + "_bl");
        for (String receptor : receptors) names.add(receptor + "_br");
        columns = List.copyOf(names);

        var lRows = index(ligands);
        var rRows = index(receptors);
        ligandIndex = new int[n];
        receptorIndex = new int[n];
        for (int j = 0; j < n; j++) {
            ligandIndex[j] = lRows.get(interactions.get(j).ligand());
            receptorIndex[j] = rRows.get(interactions.get(j).receptor());
        }
    }

    private static Map<String, Integer> index(List<String> names) {
        var result = new HashMap<String, Integer>();
        for (int i = 0; i < names.size(); i++) result.put(names.get(i), i);
        return result;
    }

    /** Accumulate each gene's partners in source dictionary insertion order. */
    void score(double[] first, double[] second, double[] out) {
        Arrays.fill(out, al, out.length, 0.0);
        for (int j = 0; j < interactions.size(); j++) {
            var interaction = interactions.get(j);
            int l = interaction.ligandColumn(), r = interaction.receptorColumn();
            double ab = first[l] * second[r], ba = second[l] * first[r];
            if (ab < 0 || ba < 0) {
                throw new IllegalArgumentException("Spyrrow math domain error for " + interaction.key()
                        + ": the used ligand/receptor expression product is negative.");
            }
            ab = Math.sqrt(ab);
            ba = Math.sqrt(ba);
            out[j] = ab;
            out[interactions.size() + j] = ba;
            int li = ligandIndex[j], ri = receptorIndex[j];
            out[al + li] += ab;
            out[ar + ri] += ba;
            out[bl + li] += ba;
            out[br + ri] += ab;
        }
    }
}
