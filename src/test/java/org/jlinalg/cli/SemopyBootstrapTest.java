/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import static org.junit.jupiter.api.Assertions.*;

class SemopyBootstrapTest {
    @TempDir Path directory;

    private static final SemopyPaths.Graph GRAPH = new SemopyPaths.Graph(List.of("X","M","Y"),
            new int[][]{{},{0},{0,1}}, new String[][]{{},{""},{"",""}});
    private static final List<int[]> ROUTES = List.of(new int[]{0,1,2});

    private static double[][] observations() {
        double[][] rows = new double[43][3];
        for (int i = 0; i < rows.length; i++) {
            double x = i % 11, noise = (i * 7) % 17;
            rows[i] = new double[]{x, noise + 0.25*x, (i * 13) % 19 + 0.5*x + 0.03*noise};
        }
        return rows;
    }

    @Test void seedReplaysIndependentMediationPercentilesAndTails() throws IOException {
        var options = Map.of("bootstrap","211","seed","7129");
        var warnings = new ArrayList<String>();
        SemopyBootstrap.run(options, GRAPH, observations(), ROUTES, directory, warnings);
        assertTrue(warnings.stream().anyMatch(w -> w.contains("coarse resolution")));
        Path result = directory.resolve("bootstrap.tsv");
        List<String> lines = Files.readAllLines(result);
        assertTrue(lines.get(0).contains("two_sided_sign_fraction"));
        List<String[]> effects = lines.stream().map(line -> line.split("\t",-1))
                .filter(fields -> fields[0].equals("X") && fields[1].equals("Y")
                        && List.of("indirect","path").contains(fields[2])).toList();
        assertEquals(2, effects.size());
        for (String[] row : effects) {
            if (row[2].equals("path")) assertEquals("X>M>Y",row[3]);
            // Independent two-regressor normal equations, applied to identical seeded resampling indices.
            assertEquals(0.004666419471003551, Double.parseDouble(row[4]), 1e-12);
            assertEquals("211",row[5]);
            assertEquals("7129",row[6]);
            assertEquals(-0.08060803283731661, Double.parseDouble(row[7]), 1e-12);
            assertEquals(0.17912675858478977, Double.parseDouble(row[8]), 1e-12);
            assertEquals("92",row[9]);
            assertEquals("119",row[10]);
            assertEquals(184.0/211.0,Double.parseDouble(row[11]));
        }
        Path replay = Files.createDirectory(directory.resolve("replay"));
        SemopyBootstrap.run(options, GRAPH, observations(), ROUTES, replay, new ArrayList<>());
        assertEquals(-1L, Files.mismatch(result,replay.resolve("bootstrap.tsv")));
    }

    @Test void invalidOptionsAndSingularResampleDoNotProduceIntervals() throws IOException {
        double[][] data = observations();
        for (var options : List.of(Map.of("bootstrap","30"), Map.of("seed","7"),
                Map.of("bootstrap","1","seed","7"), Map.of("bootstrap","two","seed","7"))) {
            assertThrows(IOException.class, () -> SemopyBootstrap.run(options, GRAPH, data, ROUTES,
                    directory, new ArrayList<>()));
        }
        var shortData = Arrays.copyOfRange(data,0,5);
        IOException problem = assertThrows(IOException.class, () -> SemopyBootstrap.run(
                Map.of("bootstrap","100","seed","82"), GRAPH, shortData, ROUTES, directory, new ArrayList<>()));
        assertTrue(problem.getMessage().contains("Bootstrap replicate"),problem::getMessage);
        assertFalse(Files.exists(directory.resolve("bootstrap.tsv")));
        SemopyBootstrap.run(Map.of(), GRAPH, data, ROUTES, directory, new ArrayList<>());
        assertFalse(Files.exists(directory.resolve("bootstrap.tsv")));
    }
}
