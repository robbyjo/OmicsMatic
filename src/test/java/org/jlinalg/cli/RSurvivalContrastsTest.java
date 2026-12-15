/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class RSurvivalContrastsTest {
    @TempDir Path dir;

    @Test void namedContrastsUseOffDiagonalCovarianceAndKeepDirection() throws Exception {
        var dataset = new StringBuilder("time\tevent\ta\tb\n");
        for (int i = 0; i < 42; i++) {
            dataset.append(1 + (i * 5) % 11).append('\t').append(i % 4 == 0 ? 0 : 1).append('\t')
                    .append(i % 3 == 0 ? 1 : 0).append('\t').append(i % 3 == 1 ? 1 : 0).append('\n');
        }
        Path subjects = dir.resolve("subjects.tsv"), hypotheses = dir.resolve("weights.tsv"), out = dir.resolve("fit");
        Files.writeString(subjects, dataset);
        Files.writeString(hypotheses, "contrast\tterm\tweight\nb minus a\tb\t1\nb minus a\ta\t-1\na alone\ta\t1\n");
        String[] args = {"cox", "--time", "time", "--event", "event", "--covariates", "a,b", "--input",
                subjects.toString(), "--contrasts", hypotheses.toString(), "--out", out.toString()};
        assertEquals(0, RSurvivalCli.run(args, System.out, System.err));
        var coeff = Files.readAllLines(out.resolve("coefficients.tsv"));
        var a = coeff.get(1).split("\t");
        var b = coeff.get(2).split("\t");
        var cov = Files.readAllLines(out.resolve("covariance.tsv"));
        double aa = Double.parseDouble(cov.get(1).split("\t")[2]);
        double ab = Double.parseDouble(cov.get(2).split("\t")[2]);
        double bb = Double.parseDouble(cov.get(4).split("\t")[2]);
        assertNotEquals(0, ab);
        var results = Files.readAllLines(out.resolve("contrasts.tsv"));
        assertEquals(3, results.size());
        var result = results.get(1).split("\t");
        assertEquals("b minus a", result[0]);
        assertEquals(Double.parseDouble(b[1])-Double.parseDouble(a[1]), Double.parseDouble(result[1]), 1e-14);
        assertEquals(Math.sqrt(aa + bb - 2*ab), Double.parseDouble(result[3]), 1e-14);
        var individual = results.get(2).split("\t");
        for (int i = 1; i < 8; i++) assertEquals(Double.parseDouble(a[i]), Double.parseDouble(individual[i]), 1e-12);
    }

    @Test void malformedContrastHasNoPublishedFit() throws Exception {
        Path input = dir.resolve("input.tsv"), weights = dir.resolve("weights.tsv"), out = dir.resolve("fit");
        Files.writeString(input, "t\te\tx\n1\t1\t0\n1\t1\t1\n2\t0\t0\n2\t0\t1\n");
        Files.writeString(weights, "contrast\tterm\tweight\nwrong name\ty\t1\n");
        assertEquals(2, RSurvivalCli.run(new String[]{"cox", "--time", "t", "--event", "e", "--covariates",
                "x", "--input", input.toString(), "--contrasts", weights.toString(), "--out", out.toString()},
                System.out, System.err));
        assertFalse(Files.exists(out.resolve("contrasts.tsv")));
        assertFalse(Files.exists(out.resolve("coefficients.tsv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Unknown contrast term y"));
        Files.writeString(weights, "contrast\tterm\tweight\nrepeat\tx\t1\nrepeat\tx\t2\n");
        assertThrows(IOException.class, () -> RSurvivalContrasts.read(weights));
        Files.writeString(weights, "contrast\tterm\tweight\nzero\tx\t0\n");
        assertThrows(IOException.class, () -> RSurvivalContrasts.read(weights));
    }
}
