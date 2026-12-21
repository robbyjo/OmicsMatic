/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ChemReportTest {
    @TempDir Path tmp;
    private static final String OTHER = """
            <Signal><Description>TCD2 B, Back Signal</Description><Detector>TCD2</Detector>
            <SignalId>B</SignalId><XUnits>min</XUnits><YUnits>uV</YUnits><IntegrationResults/></Signal>
            """;
    private static final String ROW = """
            <IntegrationResults>
            <RetTime>4.5</RetTime><Width>0.2</Width><Area>6.0E1</Area><AreaPercent>75</AreaPercent>
            <AreaSum>80</AreaSum><Height>8</Height>
            <TimeStart>4</TimeStart><TimeEnd>5</TimeEnd>
            <LevelStart>1</LevelStart><BaselineStart>-2</BaselineStart>
            <LevelEnd>3</LevelEnd><BaselineEnd>4</BaselineEnd>
            </IntegrationResults>
            """;
    private static final String FID = """
            <Signal><Description>FID1 A, Front Signal</Description><Detector>FID1</Detector>
            <SignalId>A</SignalId><XUnits>min</XUnits><YUnits>pA</YUnits>
            <Start>-0.001269</Start><End>6.0</End>
            """ + ROW + ROW.replace("4.5", "4.25") + "</Signal>";
    private static final String TABLE = """
            Signal 1: FID1 A,

            Peak RetTime Type  Width     Area      Height     Area
              #   [min]        [min]   [pA*s]      [pA]         %
            ----|-------|----|-------|----------|----------|--------|
               1   1.500 BB S  0.1020 2.10000e2   18.00000 70.00000
               2   3.000 BB    0.1000  90.00000   13.00000 30.00000
            Totals :                  3.00000e2   31.00000
            """;
    private static final String HEADER = "Area Percent Report\nSorted by: Signal\n";

    private String report(String signals) {
        return "<ChemStationResult><Chromatograms>" + signals + "</Chromatograms>"
                + "<Results><Peak><Area>999</Area></Peak></Results></ChemStationResult>";
    }

    private ChemReport xml(String s) throws IOException {
        return ChemReport.read(Files.writeString(tmp.resolve("Result.xml"), "\ufeff" + s, StandardCharsets.UTF_16LE));
    }

    private ChemReport text(String s) throws IOException {
        return ChemReport.read(Files.writeString(tmp.resolve("Report.TXT"), "\ufeff" + s.replace("\n", "\r\n"),
                StandardCharsets.UTF_16LE));
    }

    @Test void xmlPreservesOrderBaselinesAndReportedDenominator() throws IOException {
        var r = xml(report(OTHER + FID));
        assertEquals("XML", r.format());
        assertEquals(80, r.areaSum());
        assertEquals(-0.001269, r.start());
        assertEquals(6, r.end());
        assertEquals(2, r.peaks().size());
        assertEquals(new ChemReport.Peak(4.5, 60, 75, 8, .2, 4, 5, -2, 4), r.peaks().get(0));
        assertEquals(4.25, r.peaks().get(1).rt());
        assertEquals(150, r.peaks().stream().mapToDouble(ChemReport.Peak::percent).sum());
    }

    @Test void ignoresOtherDetectorAndSummedPeakLabels() throws IOException {
        var r = text(HEADER + TABLE + "Signal 2: TCD2 B,\n\nSummed Peaks Report\nSignal 1: FID1 A,\n");
        assertEquals("TXT", r.format());
        assertEquals(300, r.areaSum());
        assertTrue(Double.isNaN(r.start()));
        assertTrue(Double.isNaN(r.end()));
        assertEquals(2, r.peaks().size());
        assertEquals(new ChemReport.Peak(1.5, 210, 70, 18, .102,
                Double.NaN, Double.NaN, Double.NaN, Double.NaN), r.peaks().get(0));
        assertEquals(90, r.peaks().get(1).area());
    }

    @Test void requiresUniqueMatchingDetector() {
        assertThrows(IOException.class, () -> xml(report(OTHER)));
        assertThrows(IOException.class, () -> xml(report(FID + FID)));
        assertThrows(IOException.class, () -> xml(report(FID.replace("<SignalId>A", "<SignalId>B"))));
        assertThrows(IOException.class, () -> text(HEADER + TABLE + TABLE));
        assertThrows(IOException.class, () -> text(HEADER + TABLE.replace("FID1 A", "FID1 B")));
    }

    @Test void rejectsBadUnitsAndUntrustedXmlDeclarations() {
        assertThrows(IOException.class, () -> xml(report(FID.replace("pA", "mAU"))));
        assertThrows(IOException.class, () -> text(HEADER + TABLE.replace("pA*s", "mAU*s")));
        assertThrows(IOException.class, () -> xml("<!DOCTYPE ChemStationResult>" + report(FID)));
    }

    @Test void rejectsIncompleteOrConflictingValues() {
        assertThrows(IOException.class, () -> xml(report(FID.replace("<Start>-0.001269</Start>", ""))));
        assertThrows(IOException.class, () -> xml(report(FID.replace("<End>6.0", "<End>-1"))));
        assertThrows(IOException.class, () -> xml(report(FID.replace("<End>6.0", "<End>4.9"))));
        assertThrows(IOException.class, () -> xml(report(FID.replace("<Area>6.0E1</Area>", ""))));
        assertThrows(IOException.class, () -> xml(report(FID.replace("<Height>", "<Height>8</Height><Height>"))));
        assertThrows(IOException.class, () -> xml(report(FID.replace("6.0E1", "NaN"))));
        assertThrows(IOException.class, () -> xml(report(FID.replaceFirst("80", "81"))));
        assertThrows(IOException.class, () -> xml(report(FID.replace("<TimeStart>4", "<TimeStart>5"))));
        assertThrows(IOException.class, () -> xml(report(FID).substring(0, 150)));
    }

    @Test void rejectsTruncatedOrReorderedTextRows() {
        assertThrows(IOException.class, () -> text(HEADER + TABLE.replace("70.00000", "")));
        assertThrows(IOException.class, () -> text(HEADER + TABLE.replace("30.00000", "1e999")));
        assertThrows(IOException.class, () -> text(HEADER + TABLE.replace("2   3.000", "3   3.000")));
        assertThrows(IOException.class, () -> text(HEADER + TABLE.substring(0, TABLE.indexOf("Totals"))));
        assertThrows(IOException.class, () -> text(HEADER + TABLE.replace("31.00000", "")));
    }
}
