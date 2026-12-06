package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;

import static org.junit.jupiter.api.Assertions.*;

class HdpNativeTest {
    @TempDir Path root;

    private Path put(String file, String text) throws IOException {
        Path path=root.resolve(file);
        if (file.endsWith(".gz")) {
            try (var stream=new GZIPOutputStream(Files.newOutputStream(path))) {
                stream.write(text.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(path,text);
        return path;
    }

    private Map<String,Object> calculate(String name, String category, String dp) throws IOException {
        return HdpNative.run(Map.of("category-counts",put(name+"-category.tsv.gz",category).toString(),
                "dp-counts",put(name+"-dp.tsv",dp).toString()),Files.createDirectory(root.resolve(name)));
    }

    @Test void averagesDrawsSeparatelyIncludesUnassignedMassAndHandlesMissingEntries() throws Exception {
        String c="component\tdraw\tA\tB\n0\t1\t1\t0\n0\t2\t0\t0\n0\t3\t0\t0\n0\t4\t0\t0\n"
                +"P3\t1\t10\t0\nP3\t2\t0\t5\nP3\t3\t1\t1\nP3\t4\t0\t0\n";
        String d="dp\tdraw\t0\tP3\nroot\t1\t0\t0\nroot\t2\t0\t0\nroot\t3\t0\t0\nroot\t4\t0\t0\n"
                +"sample\t1\t1\t3\nsample\t2\t4\t0\nsample\t3\t0\tNA\nsample\t4\tNaN\t2\n";
        var result=calculate("means",c,d);
        assertEquals(4L,result.get("insufficient_interval_cells"));
        assertEquals(1,result.get("components"));assertEquals(2,result.get("dps"));
        assertEquals(List.of("component\tcategory\tvalid_draws\tmean\tlower95\tupper95",
                "0\tA\t1\t1.0\tNaN\tNaN","0\tB\t1\t0.0\tNaN\tNaN",
                "P3\tA\t3\t0.5\t0.0\t1.0","P3\tB\t3\t0.5\t0.0\t1.0"),
                Files.readAllLines(root.resolve("means/category-distributions.tsv")));
        List<String> exposures=Files.readAllLines(root.resolve("means/dp-distributions.tsv"));
        assertEquals("root\tP3\t0\tNaN\tNaN\tNaN",exposures.get(2));
        assertEquals("sample\t0\t2\t0.625\t0.25\t1.0",exposures.get(3));
        String[] values=exposures.get(4).split("\t");
        assertEquals("3",values[2]);assertEquals(7/12.0,Double.parseDouble(values[3]),1e-15);
        assertEquals("4\t1\t0.944",Files.readAllLines(root.resolve("means/summary.tsv")).get(1));
    }

    @Test void hpdUsesTheFirstTiedMinimumAndNearestEvenGap() throws Exception {
        StringBuilder c=new StringBuilder("component\tdraw\tA\tB\n"), d=new StringBuilder("dp\tdraw\t0\n");
        for (int i=0;i<30;i++) {
            c.append("0\t").append(i+1).append('\t').append(i).append('\t').append(64-i).append('\n');
            d.append("sample\t").append(i+1).append("\t1\n");
        }
        calculate("ties",c.toString(),d.toString());
        String[] interval=Files.readAllLines(root.resolve("ties/category-distributions.tsv")).get(1).split("\t");
        assertEquals("30",interval[2]);assertEquals("0.0",interval[4]);assertEquals("0.4375",interval[5]);
    }

    @Test void retainsUndefinedAllZeroOutputsAndRoundsEndpointsToFourDecimals() throws Exception {
        var empty=calculate("empty","component\tdraw\tA\n0\t1\t0\n","dp\tdraw\t0\nroot\t1\t0\n");
        assertTrue(empty.get("warnings").toString().contains("explained proportion"));
        assertEquals("1\t0\tNaN",Files.readAllLines(root.resolve("empty/summary.tsv")).get(1));
        calculate("round","component\tdraw\tA\tB\n0\t1\t1\t2\n0\t2\t2\t1\n","dp\tdraw\t0\ns\t1\t3\ns\t2\t3\n");
        assertEquals("0\tA\t2\t0.5\t0.3333\t0.6667",Files.readAllLines(root.resolve("round/category-distributions.tsv")).get(1));
    }

    @Test void rejectsReorderedOrIncompatibleDrawsAndInvalidPosteriorCounts() {
        String c="component\tdraw\tA\n0\t1\t1\nP1\t1\t2\n",d="dp\tdraw\t0\tP1\nroot\t1\t1\t2\n";
        assertThrows(IOException.class,()->calculate("reordered",c,d.replace("0\tP1","P1\t0")));
        assertThrows(IOException.class,()->calculate("missing",c,d+"root\t2\t1\t2\n"));
        assertThrows(IOException.class,()->calculate("draw",c.replace("P1\t1","P1\t3"),d));
        assertThrows(IOException.class,()->calculate("repeat",c+"0\t1\t0\n",d));
        assertThrows(IOException.class,()->calculate("negative",c,d.replace("1\t2\n","1\t-2\n")));
        assertThrows(IOException.class,()->calculate("invalid",c,d.replace("1\t2\n","1\tInfinity\n")));
    }
}
