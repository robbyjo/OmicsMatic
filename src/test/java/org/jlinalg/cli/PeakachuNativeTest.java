/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PeakachuNativeTest {
    @TempDir Path temp;
    static final String HEADER = "tree\tnode\tleft\tright\tfeature\tthreshold\tclass0\tclass1\n";

    private Path forest(String name, String nodes) throws IOException {
        return Files.writeString(temp.resolve(name), "peakachu-forest-v1\t9\t1\n" + HEADER + nodes);
    }

    private Path map(boolean singleton) throws IOException {
        int n = 42, count = n*(n+1)/2;
        int[] row = new int[count], col = new int[count], value = new int[count], offsets = new int[n+1];
        int next = 0;
        for (int r = 0; r < n; r++) {
            offsets[r] = next;
            for (int c = r; c < n; c++) {
                row[next] = r;
                col[next] = c;
                value[next++] = c-r == 8 && (r == 10 || !singleton && r == 20) ? 80 : 1;
            }
        }
        offsets[n] = next;
        var path = temp.resolve("contacts.cool");
        try (var file = HdfFile.write(path)) {
            file.putAttribute("format","HDF5::Cooler");
            file.putAttribute("format-version",3);
            file.putAttribute("bin-size",100);
            file.putAttribute("storage-mode","symmetric-upper");
            var chrom = file.putGroup("chroms");
            chrom.putDataset("name",new String[]{"chr21"});
            chrom.putDataset("length",new int[]{n*100});
            var bins = file.putGroup("bins");
            bins.putDataset("chrom",new int[n]);
            bins.putDataset("start",IntStream.range(0,n).map(i -> i*100).toArray());
            bins.putDataset("end",IntStream.rangeClosed(1,n).map(i -> i*100).toArray());
            bins.putDataset("weight",IntStream.range(0,n).mapToDouble(i -> 2.0).toArray());
            var indexes = file.putGroup("indexes");
            indexes.putDataset("chrom_offset",new int[]{0,n});
            indexes.putDataset("bin1_offset",offsets);
            var pixels = file.putGroup("pixels");
            pixels.putDataset("bin1_id",row);
            pixels.putDataset("bin2_id",col);
            pixels.putDataset("count",value);
        }
        return path;
    }

    private int run(Path output, Path map, Path model, String weight, String threshold) {
        return JLinAlgCli.run(new String[]{"peakachu","score-chromosome","--map",map.toString(),"--chromosome",
                "chr21","--forest",model.toString(),"--lower","7","--upper","9","--weight",weight,
                "--minimum-prob",threshold,"--out",output.toString()},System.out,System.err);
    }

    @Test void decreasingIsotonicIgnoresUnobservedDistancesAndInterpolates() throws Exception {
        assertArrayEquals(new double[]{6,6,4.5,3,3,3,3}, PeakachuContact.isotonic(new double[]{0,6,0,2,0,4,0}));
        assertThrows(IOException.class, () -> PeakachuContact.isotonic(new double[]{0,0}));
    }

    @Test void float32ThresholdAndLeafProportions() throws Exception {
        var model = PeakachuForest.read(forest("forest.tsv","0\t0\t1\t2\t0\t0.5\t2\t3\n"
                +"0\t1\t-1\t-1\t-2\t-2\t3\t1\n0\t2\t-1\t-1\t-2\t-2\t1\t3\n"));
        var features = new float[9];
        features[0] = (float)(0.5 + 1e-12);
        assertEquals(0.25,model.probability(features));
        features[0] = Math.nextUp(0.5f);
        assertEquals(0.75,model.probability(features));
    }

    @Test void reflectedGaussianAndRowMajorFloatFeaturesMatchScipy() throws Exception {
        var pixels = new ScHiClusterCooler.Pixels(new int[]{2,2,2,3,3,3,4,4,4},
                new int[]{7,8,9,7,8,9,7,8,9}, new double[]{3,15,6,4,29,20,1,1,3});
        var map = new PeakachuContact(15, pixels, null);
        double[] expected = new double[15];
        Arrays.fill(expected, 1);
        var window = new PeakachuScorer.Window(1);
        assertTrue(window.extract(map, expected, 14, 3, 8));
        assertTrue(window.finiteRange);
        assertArrayEquals(new float[]{0.45102790f,0.90515560f,0.99602705f,0.35709333f,
                0.82983243f,1f,0f,0.32775027f,0.49858639f}, window.features);
    }

    @Test void nonTreeInputIsRejected() throws Exception {
        var bad = forest("bad.tsv","0\t0\t1\t1\t0\t0.5\t2\t3\n0\t1\t-1\t-1\t-2\t-2\t3\t1\n");
        assertThrows(IOException.class, () -> PeakachuForest.read(bad));
    }

    @Test void rawAndWeightedOutputsPreserveProbabilityCoordinatesAndSelectedSignal() throws Exception {
        var input = map(false);
        var model = forest("leaf.tsv","0\t0\t-1\t-1\t-2\t-2\t1\t3\n");
        Path raw = temp.resolve("raw"), balanced = temp.resolve("balanced");
        assertEquals(0,run(raw,input,model,"raw","0.5"));
        assertEquals(0,run(balanced,input,model,"weight","0.5"));
        var rows = Files.readAllLines(raw.resolve("scores.bedpe"));
        assertEquals(List.of("chr21\t1000\t1100\tchr21\t1800\t1900\t0.75\t80.0",
                "chr21\t2000\t2100\tchr21\t2800\t2900\t0.75\t80.0"),rows);
        assertEquals(rows.stream().map(s -> s.replace("80.0","320.0")).toList(),
                Files.readAllLines(balanced.resolve("scores.bedpe")));
        var exact = temp.resolve("strict");
        assertEquals(0,run(exact,input,model,"raw","0.75"));
        assertEquals(0,Files.size(exact.resolve("scores.bedpe")));
        assertTrue(Files.readString(exact.resolve("WARNINGS.md")).contains("No pixels"));
    }

    @Test void singletonAndMissingPrerequisiteAndExistingOutput() throws Exception {
        var input = map(true);
        var model = forest("leaf.tsv","0\t0\t-1\t-1\t-2\t-2\t1\t3\n");
        var singleton = temp.resolve("single");
        assertEquals(0,run(singleton,input,model,"raw","0"));
        assertTrue(Files.readString(singleton.resolve("WARNINGS.md")).contains("one eligible window"));
        assertEquals(2,run(singleton,input,model,"raw","0"));
        var unavailable = temp.resolve("missing");
        assertEquals(3,run(unavailable,temp.resolve("missing.cool"),model,"raw","0"));
        assertFalse(Files.exists(unavailable.resolve("scores.bedpe")));
    }
}
