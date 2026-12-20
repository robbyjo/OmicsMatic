/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Base64;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class HumanFragmentsCliTest {
    @TempDir Path dir;
    private static final String HEADER = "scannum\tprecursor_neutral_mass\tcharge\thit_rank\tpeptide\tmodification_info\n";
    private static final String TOP = "8\t572.328212\t2\t1\tAAAAAAK\t\n";

    private static String array(int cv, double... values) {
        var buffer = ByteBuffer.allocate(8 * values.length).order(ByteOrder.LITTLE_ENDIAN);
        for (double v : values) buffer.putDouble(v);
        String body = Base64.getEncoder().encodeToString(buffer.array());
        return "<binaryDataArray encodedLength=\"" + body.length() + "\"><cvParam accession=\"MS:" + cv
                + "\"/><cvParam accession=\"MS:1000523\"/><cvParam accession=\"MS:1000576\"/><binary>" + body
                + "</binary></binaryDataArray>";
    }

    private Path mzml() throws IOException {
        return Files.writeString(dir.resolve("single.mzML"),
                "<mzML xmlns=\"http://psi.hupo.org/ms/mzml\"><run><spectrumList count=\"1\">"
                + "<spectrum id=\"scan=8\" defaultArrayLength=\"3\"><cvParam accession=\"MS:1000511\" value=\"2\"/>"
                + "<cvParam accession=\"MS:1000127\"/><binaryDataArrayList count=\"2\">"
                + array(1000514,72.04439047,147.11280447,313.9) + array(1000515,12,6,0)
                + "</binaryDataArrayList></spectrum></spectrumList></run></mzML>");
    }

    private Path match(int expected, String input, String... options) throws Exception {
        var dest = dir.resolve("result");
        var args = new ArrayList<>(List.of("match","--spectra",mzml().toString(),"--out",dest.toString(),
                "--no-log","--no-config"));
        if (input != null) args.addAll(List.of("--input",Files.writeString(dir.resolve("cand.tsv"),HEADER+input).toString()));
        args.addAll(List.of(options));
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages)) {
            assertEquals(expected, HumanFragmentsCli.run(args.toArray(String[]::new),stream,stream),messages::toString);
        }
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("Licensed MSFragger execution skipped"));
        if (expected == 2) {
            assertTrue(messages.toString().contains("FAIL2"));
            assertFalse(Files.exists(dest.resolve("matches.tsv")));
        }
        if (expected == 3) assertTrue(messages.toString().contains("SKIP3"));
        return dest;
    }

    @Test void precursorHandoffUsesScanAndLocalizationCount() throws Exception {
        var db = Files.writeString(dir.resolve("human.fa"),">target\nAAAAAAK\n");
        var query = Files.writeString(dir.resolve("query.tsv"),"index\tspectrum\tcharge\tobserved_mass\n1\tq.8.8.2\t2\t572.328212\n");
        var bundle = dir.resolve("precursors");
        assertEquals(0,HumanPrecursorsCli.run(new String[]{"--queries",query.toString(),"--fasta",db.toString(),
                "--out",bundle.toString(),"--emit-candidates"},System.out,System.err));
        var dest = match(0,null,"--precursors",bundle.toString(),"--ppm","5","--details","true");
        var result = Files.readAllLines(dest.resolve("matches.tsv"));
        assertEquals(2,result.size());
        assertTrue(result.get(1).contains("\tAAAAAAK\ttarget\tTARGET\t\t2\tOK\t1\t1\t100.0\t50.0\t2\t"));
        assertEquals(Math.log(5000),Double.parseDouble(result.get(1).split("\t")[15]),1e-12);
        assertEquals(3,Files.readAllLines(dest.resolve("pairs.tsv")).size());
    }
    @Test void rankTiesRetainBothRows() throws Exception {
        var dest = match(0, TOP + TOP.replace("\t1\tA","\t2\tA"), "--da","0.02");
        var rows = Files.readAllLines(dest.resolve("matches.tsv"));
        assertEquals(3,rows.size());
        assertTrue(rows.get(1).endsWith("\t1\t2"));
        assertTrue(rows.get(2).endsWith("\t1\t2"));
        assertTrue(Files.readString(dest.resolve("summary.tsv")).contains("tied_leaders\t1"));
    }
    @Test void missingScanPreservesPartialResultAndExplicitStatus() throws Exception {
        var dest = match(3,TOP + TOP.replace("8\t572","9\t572"),"--da","0.02");
        String rows = Files.readString(dest.resolve("matches.tsv"));
        assertTrue(rows.contains("\tMISSING_SCAN\t"));
        assertTrue(rows.contains("\tOK\t"));
    }
    @Test void noScoresWhenTooFewPeaks() throws Exception {
        var dest = match(0,TOP,"--ppm","20","--min-peaks","4");
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("no_result"));
        assertTrue(Files.readString(dest.resolve("matches.tsv")).contains("TOO_FEW_PEAKS"));
    }
    @Test void rejectResidueMismatch() throws Exception {
        match(2, TOP.replace("AK\t\n","AK\t5C(57.02146)\n"), "--da","0.02");
    }
    @Test void rejectMixedRunsBeforeMatching() throws IOException {
        Path queries = dir.resolve("matches.tsv");
        Files.writeString(dir.resolve("candidates.tsv"),
                "index\tprotein\tstart\tend\tpeptide\toxidations\tacetyl\tlocalizations\tclass\n");
        for (String other : List.of("B.9.9.2", "9", "9.9.2")) {
            Files.writeString(queries,"index\tspectrum\tcharge\tobserved_mass\ttarget_candidates\tdecoy_candidates\n"
                    + "1\tA.8.8.2\t2\t572.33\t0\t0\n2\t" + other + "\t2\t572.35\t0\t0\n");
            Exception failure = assertThrows(Exception.class, () -> HumanFragmentCandidates.precursor(dir));
            assertTrue(failure.getMessage().contains("Mixed spectrum runs"));
        }
        Files.writeString(queries,Files.readString(queries).replace("\t9.9.2\t", "\tA.9.9.2\t"));
        assertTrue(HumanFragmentCandidates.precursor(dir).isEmpty());
    }
    @Test void duplicateCandidateFails() throws Exception { match(2,TOP+TOP,"--da","0.02"); }
    @Test void inputSourceCannotBeMissing() throws Exception {
        match(3,null,"--precursors",dir.resolve("missing").toString(),"--da","0.02");
    }
    @Test void bothToleranceUnitsFail() throws Exception { match(2,TOP,"--da","0.01","--ppm","5"); }
    @Test void siteAndTerminalMassAffectOnlyContainingIons() {
        var c = new HumanFragmentCandidates.Candidate(1,1,3,600,"CAMK","N-acetyl, 1C(57.02146), 3M(15.9949)","","",0);
        var ions = HumanFragmentCandidates.ions(c,4);
        assertEquals(12,ions.size());
        assertEquals(103.009185+57.021460+42.010600+HumanFragmentCandidates.PROTON,ions.get(0).mz(),1e-9);
        assertEquals(128.094963+18.010565+HumanFragmentCandidates.PROTON,ions.get(1).mz(),1e-9);
        assertEquals((128.094963+18.010565+131.040485+15.9949)/2+HumanFragmentCandidates.PROTON,ions.get(7).mz(),1e-9);
    }

    @Test void oxidationPositionsAreExpandedAndTruncationIsRejected() throws IOException {
        Files.writeString(dir.resolve("matches.tsv"),
                "index\tspectrum\tcharge\tobserved_mass\ttarget_candidates\tdecoy_candidates\n4\t8\t2\t800\t1\t0\n");
        String text = "index\tprotein\tstart\tend\tpeptide\toxidations\tacetyl\tlocalizations\tclass\n"
                + "4\tprot\t3\t9\tMAMAAAK\t1\t0\t2\tDECOY\n";
        Files.writeString(dir.resolve("candidates.tsv"),text.replace("DECOY","TARGET"));
        var candidates = HumanFragmentCandidates.precursor(dir).get(8);
        assertEquals(2,candidates.size());
        assertEquals("1M(15.9949)",candidates.get(0).modifications());
        assertEquals("3M(15.9949)",candidates.get(1).modifications());
        Files.writeString(dir.resolve("candidates.tsv"),text);
        assertThrows(IllegalArgumentException.class,() -> HumanFragmentCandidates.precursor(dir));
        Files.writeString(dir.resolve("candidates.tsv"),text.substring(0,text.indexOf('\n')+1));
        assertThrows(IllegalArgumentException.class,() -> HumanFragmentCandidates.precursor(dir));
    }
}
