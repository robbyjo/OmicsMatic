/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LocusZoomNativeTest {
    @TempDir Path root;
    private static final String FIELDS="variant\tchromosome\tposition\tp\n";

    private static List<String> tsv(String line) throws IOException {
        try (var parser=org.apache.commons.csv.CSVParser.parse(line,org.apache.commons.csv.CSVFormat.TDF)) {
            return parser.iterator().next().toList();
        }
    }

    private int plot(String result,String region,String... extra) {
        var args=new ArrayList<>(List.of("--input",root.resolve("summary.tsv.gz").toString(),"--region",region,
                "--build","GRCh37","--out",root.resolve(result).toString()));
        args.addAll(List.of(extra));
        return LocusZoomNative.run(args.toArray(String[]::new),System.out,System.err);
    }
    private void input(String source) throws IOException {
        try (var output=new GZIPOutputStream(Files.newOutputStream(root.resolve("summary.tsv.gz")))) {
            output.write(source.getBytes(StandardCharsets.UTF_8));
        }
    }

    @Test void strongestMarkerHandlesTinyPvaluesAndMissingRowsWithoutClamping() throws Exception {
        input(FIELDS+"edge\t1\t100\t1\nr&a\t1\t200\t1e-1000\ntied\t1\t300\t1.0e-1000\n"
                +"absent\t1\t250\tNA\noutside\tchr1\t200\t1e-2000\n");
        assertEquals(0,plot("out","1:100-300","--title","A < B & G×E"));
        var p=Files.readAllLines(root.resolve("out/points.tsv"));
        assertEquals(4,p.size());
        assertEquals(List.of("r&a","1","200","1e-1000","1000.0","true","NA","lead","#7D26CD"),tsv(p.get(2)));
        assertTrue(p.get(3).contains("\tfalse\tNA\tno_ld\t"));
        assertTrue(Files.readString(root.resolve("out/summary.tsv")).contains("\tclosed\t3\tr&a\t200\traw\t1\t1\t0\t2"));
        var parsed=DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(root.resolve("out/region.svg").toFile());
        assertEquals("A < B & G×E",parsed.getElementsByTagName("title").item(0).getTextContent());
        var groups=parsed.getElementsByTagName("g");
        long variantMarks=java.util.stream.IntStream.range(0,groups.getLength())
                .mapToObj(i -> (org.w3c.dom.Element)groups.item(i)).filter(g -> g.hasAttribute("data-variant")).count();
        assertEquals(3,variantMarks);
    }

    @Test void suppliedPairOrientationAndRightClosedBoundariesAgreeWithStandaloneR() throws Exception {
        input(FIELDS+"lead\t2\t11\t1\nx\t2\t12\t.02\ny\t2\t13\t.001\nz\t2\t14\t.3\n");
        Path ld=root.resolve("ld.tsv");
        Files.writeString(ld,"snp1\tsnp2\tdprime\trsquare\nx\tlead\t.9\t.2\nlead\ty\t.9\t.8\n"
                +"lead\tx\t.9\t.20\ny\tz\t1\t1\n");
        assertEquals(0,plot("out","2:10-20","--lead","lead","--ld",ld.toString()));
        var rows=Files.readAllLines(root.resolve("out/points.tsv"));
        assertEquals(List.of("[0,0.2]","#000080"),tsv(rows.get(2)).subList(7,9));
        assertEquals(List.of("(0.6,0.8]","#FFA500"),tsv(rows.get(3)).subList(7,9));
        assertEquals(List.of("no_ld","#999999"),tsv(rows.get(4)).subList(7,9));
        assertEquals("(0.8,1]",LocusZoomNative.color(false,new BigDecimal(".80000000000000001")).label());
        assertEquals(0,plot("open","2:11-14","--bounds","open"));
        assertEquals(3,Files.readAllLines(root.resolve("open/points.tsv")).size());
    }

    @Test void conflictingLdCannotLeavePartialPlotOrPointTable() throws Exception {
        input(FIELDS+"a\t1\t10\t.2\nb\t1\t12\t.3\n");
        Path ld=root.resolve("conflict");
        Files.writeString(ld,"snp1\tsnp2\trsquare\na\tb\t.1\nb\ta\t.11\n");
        assertEquals(2,plot("out","1:10-12","--ld",ld.toString()));
        assertFalse(Files.exists(root.resolve("out/points.tsv")));
        assertTrue(Files.readString(root.resolve("out/WARNINGS.md")).contains("Conflicting LD"));
    }

    @Test void rejectsMissingLeadsZeroPAndDuplicateIdentities() throws Exception {
        input(FIELDS+"a\t1\t10\t.01\n");
        assertEquals(2,plot("lead","1:10-10","--lead","other"));
        assertEquals(2,plot("region","1:11-10"));
        assertEquals(2,plot("empty","2:1-2"));
        input(FIELDS+"a\t1\t10\t0\n");
        assertEquals(2,plot("zero","1:10-10"));
        input(FIELDS+"a\t1\t10\t.01\na\t1\t12\t.02\n");
        assertEquals(2,plot("duplicate","1:10-12"));
    }

    @Test void loggedInteractionPvaluesAllowZeroAndSingleBaseRegions() throws Exception {
        input("variant\tchromosome\tposition\tneg_log10_p\nedge\tX\t1234\t0\n");
        assertEquals(0,plot("out","X:1234-1234","--p-scale","neg-log10"));
        var svg=Files.readString(root.resolve("out/region.svg"));
        assertTrue(svg.contains("M515.0 388.0l7 7"));
        assertFalse(svg.contains("NaN"));
    }
}
