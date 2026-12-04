/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ArribaCliTest {
    @TempDir Path dir;

    @Test void mapsHistoricalSeparateReadsAndVersionSpecificSequenceSwitches() throws IOException {
        var paths = new LinkedHashMap<String,Path>();
        for (String k : List.of("bam", "chimeric", "gtf", "assembly", "blacklist", "known-fusions")) paths.put(k, dir.resolve(k));
        var opts = Map.of("version", "1.2.0", "strandedness", "reverse", "fusion-transcript", "true",
                "peptide-sequence", "true", "read-identifiers", "true");
        var args = ArribaCli.callerArguments(opts, paths, dir);
        for (var pair : Map.of("-x","bam", "-c","chimeric", "-a","assembly", "-g","gtf", "-b","blacklist", "-k","known-fusions").entrySet())
            assertEquals(paths.get(pair.getValue()).toString(), args.get(args.indexOf(pair.getKey()) + 1));
        assertEquals("reverse", args.get(args.indexOf("-s") + 1));
        assertTrue(args.containsAll(List.of("-T", "-P", "-I")));
        assertEquals(dir.resolve("fusions.tsv").toString(), args.get(args.indexOf("-o") + 1));
        assertEquals(dir.resolve("fusions.discarded.tsv").toString(), args.get(args.indexOf("-O") + 1));
        assertFalse(args.contains("-X"));
    }

    @Test void distinguishesModernAnnotationsFromHistoricalSwitchesAndPreservesDefaults() throws IOException {
        Map<String,Path> inputs = Map.of("bam", dir.resolve("within.bam"), "gtf", dir.resolve("human.gtf"),
                "assembly", dir.resolve("GRCh38.fa"), "tags", dir.resolve("tags"), "protein-domains", dir.resolve("domains"));
        Map<String,String> options = Map.of("version","2.3.0", "tags","tags", "protein-domains","domains", "discarded-details","true",
                "disable-filters", "blacklist");
        var args = ArribaCli.callerArguments(options, inputs, dir);
        assertFalse(args.contains("-c"));
        assertFalse(args.contains("-s"));
        assertFalse(args.contains("-b"));
        assertTrue(args.containsAll(List.of("-t", "-p", "-X", "-f", "blacklist")));
        assertThrows(IOException.class, () -> ArribaCli.callerArguments(Map.of("version","1.2.0","tags","tags"), inputs, dir));
        assertThrows(IOException.class, () -> ArribaCli.callerArguments(Map.of("version","2.3.0","read-identifiers","true"), inputs, dir));
        assertThrows(IOException.class, () -> ArribaCli.callerArguments(Map.of("version","2.3.0"), inputs, dir));
    }

    @Test void readsEvidenceByHeaderAndAcceptsAnOriginalHeaderOnlyReport() throws IOException {
        Path table = dir.resolve("fusions.tsv");
        String common = "#gene1\tgene2\tstrand1(gene/fusion)\tstrand2(gene/fusion)\tbreakpoint1\tbreakpoint2\t"
                + "site1\tsite2\ttype\tdirection1\tdirection2\tsplit_reads1\tsplit_reads2\tdiscordant_mates\tcoverage1\tcoverage2\t"
                + "confidence\tclosest_genomic_breakpoint1\tclosest_genomic_breakpoint2\tfilters\tfusion_transcript\treading_frame\t"
                + "peptide_sequence\tread_identifiers";
        String call = "A\tB\t+/+\t-/+\t1:101\t2:202\texon\texon\ttranslocation\tupstream\tdownstream\t3\t0\t2\t10\t12\t"
                + "high\t.\t.\t.\t.\t.\t.\t.";
        Files.writeString(table, common + "\n");
        assertEquals(0, ArribaCli.reportRows(table, "1.2.0"));
        Files.writeString(table, common + "\n" + call + "\n");
        assertEquals(1, ArribaCli.reportRows(table, "1.2.0"));
        assertThrows(IOException.class, () -> ArribaCli.reportRows(table, "2.3.0"));
        Files.writeString(table, common + "\n" + call.replace("2:202", "2:unknown") + "\n");
        assertThrows(IOException.class, () -> ArribaCli.reportRows(table, "1.2.0"));
        Files.writeString(table, common + "\n" + call.replace("downstream\t3", "downstream\t-3") + "\n");
        assertThrows(IOException.class, () -> ArribaCli.reportRows(table, "1.2.0"));
    }

    @Test void missingRuntimeSkipsWithReleaseAndActionAndPreservesExistingOutput() throws IOException {
        Path input = Files.writeString(dir.resolve("file"), "placeholder");
        Path target = dir.resolve("run");
        var output = new ByteArrayOutputStream();
        var stream = new PrintStream(output);
        String[] args = {"--version", "1.2.0", "--bam", input.toString(), "--assembly", input.toString(),
                "--gtf", input.toString(), "--blacklist", input.toString(), "--executable", dir.resolve("absent").toString(),
                "--out", target.toString()};
        assertEquals(3, ArribaCli.run(args, stream, stream));
        assertFalse(Files.exists(target.resolve("results")));
        assertTrue(Files.readString(target.resolve("WARNINGS.md")).contains("releases/tag/v1.2.0"));
        assertTrue(output.toString().contains("SKIPPED."));
        assertTrue(Files.readString(target.resolve("manifest.yaml")).contains("analysis_status: skipped"));
        assertEquals(2, ArribaCli.run(args, stream, stream));
        assertTrue(Files.readString(target.resolve("manifest.yaml")).contains("analysis_status: skipped"));
    }
}
