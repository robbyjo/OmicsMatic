/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SamReaderFactory;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FgbioAdjacencyTest {
    @TempDir Path dir;

    @Test void adjacencyUsesCountGradientAndTransitiveChildren() {
        var input = new ArrayList<String>();
        for (var entry : Map.of("AAAAAA",256,"TAAAAA",128,"TTAAAA",64,"TTTAAA",32,"TTTTAA",16).entrySet())
            input.addAll(Collections.nCopies(entry.getValue(),entry.getKey()));
        assertEquals(Set.of(0L), new HashSet<>(FgbioAdjacency.assign(input,1,new long[1]).values()));
        var regression = FgbioAdjacency.assign(List.of("CGGGGG","GTGGGG","GGGGGG","CTCACA","TGCAGT","CTCACA","CGGGGG"),1,new long[1]);
        assertEquals(regression.get("CGGGGG"), regression.get("GTGGGG"));
        assertEquals(regression.get("CGGGGG"), regression.get("GGGGGG"));
        assertEquals(3, new HashSet<>(regression.values()).size());
        var equal = FgbioAdjacency.assign(List.of("AAAA","AAAT","AAAA","AAAT"),1,new long[1]);
        assertNotEquals(equal.get("AAAA"),equal.get("AAAT"));
    }

    @Test void thresholdPrecedesUmiErrorsAndNativeCommandPublishesOrderedFamilies() throws Exception {
        Path sam = dir.resolve("queries.sam");
        StringBuilder input = new StringBuilder("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n");
        for (String[] row : new String[][]{{"z","31","AAAA"},{"c","30","AAAT"},{"a","30","AAAA"},{"reject","29",""}}) {
            input.append(row[0]).append("\t0\tchr1\t21\t").append(row[1]).append("\t4M\t*\t0\t0\tACGT\tIIII");
            if (!row[2].isEmpty()) input.append("\tRX:Z:").append(row[2]);
            input.append('\n');
        }
        Files.writeString(sam,input);
        Path out = dir.resolve("ok");
        assertEquals(0, command(sam,out));
        try (var reader = SamReaderFactory.makeDefault().open(out.resolve("output.bam"))) {
            assertEquals("unsorted:template-coordinate", reader.getFileHeader().getAttribute("SS"));
            List<String> observed = new ArrayList<>();
            reader.forEach(r -> observed.add(r.getReadName()+"="+r.getStringAttribute("MI")));
            assertEquals(List.of("a=0","c=0","z=0"),observed);
        }
        assertEquals("3\t1\t1\t1",Files.readAllLines(out.resolve("family-size-histogram.txt")).get(1));
        assertTrue(Files.readString(out.resolve("manifest.yaml")).contains("poor_alignment: 1"));
        assertEquals(2, command(sam,out));
    }

    @Test void missingOrMalformedInputWritesAnActionAndOmitsPartialOutputs() throws Exception {
        Path sam = dir.resolve("no.sam");
        Path skipped = dir.resolve("skip");
        assertEquals(3,command(sam,skipped));
        assertTrue(Files.readString(skipped.resolve("WARNINGS.md")).contains("readable aligned"));
        Files.writeString(sam,"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\nr\t0\tchr1\t20\t60\t4M\t*\t0\t0\tACGT\tIIII\n");
        Path failed = dir.resolve("fail");
        assertEquals(2,command(sam,failed)); assertFalse(Files.exists(failed.resolve("output.bam")));
        assertTrue(Files.readString(failed.resolve("WARNINGS.md")).contains("Missing raw UMI RX"));
    }

    @Test void allFilteredProducesHeaderOnlyHistogramAndProminentWarning() throws Exception {
        Path sam = dir.resolve("filtered.sam");
        Files.writeString(sam,"@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\nr\t0\tchr1\t20\t29\t4M\t*\t0\t0\tACGT\tIIII\n");
        Path out = dir.resolve("empty");
        assertEquals(0, command(sam,out));
        assertEquals(1,Files.readAllLines(out.resolve("family-size-histogram.txt")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No molecular families"));
    }

    private int command(Path input, Path out) {
        try (var log = new PrintStream(OutputStream.nullOutputStream())) {
            return JLinAlgCli.run(new String[]{"fgbio","group-native","--input",input.toString(),"--out",out.toString()},log,log);
        }
    }
}
