package org.jlinalg.cli;

import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/** Inspect the complete null spectrum from the compiled production null-model and input code. */
public final class SeakSpectrumProbe {
    private SeakSpectrumProbe() { }

    public static void main(String[] args) throws Exception {
        Path directory = Path.of(args[0]);
        boolean binary = args[1].equals("binary");
        var cohort = SeakData.cohort(directory.resolve("samples.tsv"), "phenotype", List.of("cov1","cov2"),
                binary, new ArrayList<>());
        var scores = SeakData.scores(directory.resolve("scores.tsv"), cohort);
        var sets = SeakData.sets(directory.resolve("sets.tsv"), scores, false);
        var cond = SeakData.scores(directory.resolve("condition.tsv"), cohort);
        var mapped = SeakData.sets(directory.resolve("condition-sets.tsv"), cond, true);
        for (String mode : binary ? List.of("none","covariate") : List.of("none","covariate","g2")) {
            for (String kernel : List.of("linear","burden")) {
                for (var entry : sets.entrySet()) {
                    var terms = mapped.getOrDefault(entry.getKey(), List.of());
                    double[][] condition = terms.isEmpty() || mode.equals("none") ? null : cond.select(terms, false);
                    double[][] covariates = mode.equals("covariate") ? SeakData.append(cohort.x(),condition) : cohort.x();
                    var score = SeakNativeStatistics.test(cohort.y(),covariates,scores.select(entry.getValue(), kernel.equals("burden")),
                            mode.equals("g2") ? condition : null,binary,"auto");
                    System.out.println(args[1]+".fixed."+mode+"."+kernel+"\t"+entry.getKey()+"\t"+Arrays.toString(score.eigenvalues()));
                }
            }
        }
    }
}
