/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SamReaderFactory;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PmdtoolsOriginalTest {
    @TempDir Path tmp;
    private static final String SAM = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:1000\n"
            + "R1\t0\tchr1\t1\t60\t6M\t*\t0\t0\tTACCGT\tIIIIII\tMD:Z:0C5\n";

    private int run(String... args) {
        var sink = new PrintStream(new ByteArrayOutputStream());
        return PmdtoolsCli.run(args, sink, sink);
    }

    @Test void releaseAndPublicationLinkAreDifferentVerifiedSources() throws IOException {
        Path tag = PmdtoolsOriginal.extract("tag", Files.createDirectory(tmp.resolve("tag")));
        Path link = PmdtoolsOriginal.extract("paper-link", Files.createDirectory(tmp.resolve("link")));
        assertEquals("415dcb39850e4e0ba225b5ce4bcc86b24506a9b3660fd7d0d098305532b0d943", FollowupSupport.hash(tag));
        assertEquals("d8b11255be41b63a9cbb14945a4179703b9eb0f6e3b8dc14d2b9a2a9222a1436", FollowupSupport.hash(link));
    }

    @Test void oneReaderHandlesSamGzipAndBam() throws Exception {
        Path sam = Files.writeString(tmp.resolve("reads.sam"), SAM);
        Path gz = tmp.resolve("reads.sam.gz"), bam = tmp.resolve("reads.bam");
        try (var zip = new GZIPOutputStream(Files.newOutputStream(gz))) { Files.copy(sam, zip); }
        try (var reader = SamReaderFactory.makeDefault().open(sam.toFile());
             var writer = new SAMFileWriterFactory().makeBAMWriter(reader.getFileHeader(), true, bam.toFile())) {
            reader.forEach(writer::addAlignment);
        }
        for (Path input : List.of(sam, gz, bam)) {
            var lines = new ArrayList<String>();
            PmdtoolsInput.read(input, lines::add);
            assertEquals(3, lines.size());
            assertEquals(SAM.lines().toList().get(2), lines.get(2));
        }
    }

    @Test void terminalAndFilterUseIndependentOutputConventions() {
        var args = PmdtoolsArguments.flags(Map.of("positions","0,-1","library","single","min-baseq","12"), "terminal");
        assertTrue(args.containsAll(List.of("--customterminus", "0,-1", "--ss", "--header", "--requirebaseq", "12")));
        assertFalse(args.contains("--terminal"));
        var threshold = PmdtoolsArguments.flags(Map.of("minimum-score","0","maximum-score","4.5"), "filter");
        assertTrue(threshold.containsAll(List.of("--threshold", "0.0", "--upperthreshold", "4.5")));
        assertFalse(threshold.contains("--printDS"));
        assertThrows(IllegalArgumentException.class, () -> PmdtoolsArguments.flags(Map.of("positions","0,"), "terminal"));
        assertThrows(IllegalArgumentException.class, () -> PmdtoolsArguments.flags(Map.of("range","5"), "score"));
        assertThrows(IllegalArgumentException.class, () -> PmdtoolsArguments.flags(Map.of(), "filter"));
    }

    @Test void missingRuntimeOrInputSkipsAndPreservesUserFiles() throws IOException {
        Path sam = Files.writeString(tmp.resolve("x.sam"), SAM);
        Path out = tmp.resolve("missing");
        assertEquals(3, run("original","--operation","score","--input",sam.toString(),"--out",out.toString(),
                "--python",tmp.resolve("uninstalled-python").toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--python"));
        assertFalse(Files.exists(out.resolve("scores.txt")));
        assertEquals(3, run("original","--operation","terminal","--out",tmp.resolve("missing-input").toString()));
        assertEquals(2, run("original","--operation","terminal","--out",tmp.toString()));
        assertEquals(SAM, Files.readString(sam));
    }

    @Test void emptySelectionIsValidAndTruncatedOutputFails() throws IOException {
        Path sam = Files.writeString(tmp.resolve("output.sam"), "@SQ\tSN:chr1\tLN:20\n");
        Path log = Files.writeString(tmp.resolve("original.log"), "\" passed seqs: 0\n\" no MD field: 2\n");
        var notes = new ArrayList<String>();
        PmdtoolsOutput.verify("terminal", sam, log, Map.of(), new HashMap<>(), notes);
        assertTrue(notes.stream().anyMatch(x -> x.contains("No alignment passed")));
        assertTrue(notes.stream().anyMatch(x -> x.contains("calmd")));
        Files.writeString(log, "\" passed seqs: 1\n\" no MD field: 0\n");
        assertThrows(IOException.class, () -> PmdtoolsOutput.verify("terminal", sam, log, Map.of(), new HashMap<>(), notes));
    }

    @Test void verifiesScoreAndProfileShapes() throws IOException {
        Path log = Files.writeString(tmp.resolve("log"), "\" passed seqs: 1\n\" no MD field: 0\n");
        Path file = Files.writeString(tmp.resolve("data"), "0.1\t0.2\t0.5\t-0.69\n");
        PmdtoolsOutput.verify("score", file, log, Map.of(), new HashMap<>(), new ArrayList<>());
        Files.writeString(file, "0.4\t0.5\n");
        assertThrows(IOException.class, () -> PmdtoolsOutput.verify("score", file, log, Map.of(), new HashMap<>(), new ArrayList<>()));
        Files.writeString(file, "z\t CT\tCA\tCG\tCC\tGA\tGT\tGC\tGG\n0\t1\t0\t0\t0\t0\t0\t0\t1\t\n");
        PmdtoolsOutput.verify("deamination", file, log, Map.of("range","1"), new HashMap<>(), new ArrayList<>());
        assertThrows(IOException.class, () -> PmdtoolsOutput.verify("deamination", file, log, Map.of("range","2"), new HashMap<>(), new ArrayList<>()));
        Files.writeString(file, "C>T_at_1st_position_and_SE:\t 0\t NA\n");
        PmdtoolsOutput.verify("first", file, log, Map.of(), new HashMap<>(), new ArrayList<>());
    }
}
