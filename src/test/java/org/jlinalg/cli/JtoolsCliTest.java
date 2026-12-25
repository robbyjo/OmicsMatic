/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import javax.xml.parsers.DocumentBuilderFactory;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/** Synthetic coefficient tables with the P137 plot_summs selections and normal Wald limits. */
final class JtoolsCliTest {
    private static final String HEADER = "term\testimate\tse\n";
    private static final String GENERIC = HEADER
            + "(Intercept)\t.7\t.2\nA\t-.25\t.5\nIntercept\t1\t.5\nB\t.5\t.25\nC\t.2\t.3\n";
    private static final String WGS = """
            component\tterm\testimate\tse\tignored
            mean\t(Intercept)\t.125\t.1\t1
            mean\tPatient=C901\t1.5\t.4\t2
            mean\tPurity\t3.5\t.6\t3
            precision\t(phi)\tNA\tNA\t4
            mean\tPatient=C902\t-.75\t.2\t5
            mean\tEscapeYes\t-.2\t.3\t6
            mean\tTissueAdenoma\t.4\t.1\t7
            mean\tPatient=C903\t-.75\t.1\t8
            mean\tSampleTypeGland\t-.1\t.1\t9
            mean\tEscapeWeak\t.6\t.2\t10
            mean\tPatient=C904\t1.5\t.1\t11
            """;
    private static final String FFPE = HEADER
            + "Purity\t.25\t.12\nPatient=C501\t.1\t.03\nSampleTypeinvasive\t-.2\t.4\n"
            + "(Intercept)\t.3\t.1\nSampleTypenode\t.6\t.25\nPatient=C502\t-.4\t.7\n(phi)\t18\t2\n";
    @TempDir Path dir;
    private int attempt;

    private Path run(int expected, String data, String... options) throws IOException {
        String name = "run" + ++attempt;
        Path input = dir.resolve(name + ".tsv"), out = dir.resolve(name);
        if (data != null) Files.writeString(input, data);
        var args = new ArrayList<>(List.of("plot-summs", "--input", input.toString(), "--out", out.toString()));
        Collections.addAll(args, options);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int actual = JtoolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, actual, log.toString(UTF_8));
        }
        for (String nameOut : List.of("plot.tsv", "plot.svg"))
            assertEquals(expected == 0, Files.isRegularFile(out.resolve(nameOut)), nameOut);
        if (expected != 0) assertFalse(log.toString(UTF_8).isBlank());
        return out;
    }

    private static List<CSVRecord> rows(Path out) throws IOException {
        try (var reader = Files.newBufferedReader(out.resolve("plot.tsv"));
             var parser = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader)) {
            assertEquals(List.of("term", "label", "y", "estimate", "se", "lower", "upper"), parser.getHeaderNames());
            return parser.getRecords();
        }
    }

    private static void order(List<CSVRecord> rows, String... expected) {
        assertEquals(List.of(expected), rows.stream().map(r -> r.get("term")).toList());
    }

    private static void check(CSVRecord row, String key, double expected) {
        assertEquals(expected, Double.parseDouble(row.get(key)), 1e-11, key);
    }

    @Test void defaultsDropBothInterceptNamesAndExcludePrecisionBeforeParsing() throws IOException {
        var plot = rows(run(0, GENERIC));
        order(plot, "A", "B", "C");
        check(plot.get(0), "y", 3);
        check(plot.get(2), "y", 1);
        check(plot.get(0), "estimate", -.25);
        check(plot.get(0), "se", .5);
        check(plot.get(0), "lower", -.25 - 1.959963984540054 * .5);
        check(plot.get(0), "upper", -.25 + 1.959963984540054 * .5);
        var mean = rows(run(0, "component\tterm\testimate\tse\textra\n"
                + "precision\tduplicate\tbad\tbad\tNA\nmean\tduplicate\t2\t.1\tignored\n"));
        order(mean, "duplicate");
        check(mean.get(0), "estimate", 2);
    }

    @Test void omissionOverridesDefaultsAndExponentiationFollowsIntervalConstruction() throws IOException {
        var plot = rows(run(0, GENERIC, "--omit", "A,C", "--level", "0.90", "--exp", "true"));
        order(plot, "(Intercept)", "Intercept", "B");
        var b = plot.get(2);
        check(b, "estimate", Math.exp(.5));
        check(b, "lower", Math.exp(.5 - 1.6448536269514722 * .25));
        check(b, "upper", Math.exp(.5 + 1.6448536269514722 * .25));
    }

    @Test void namedTermsSetTheOrderAndShareOnePositionForRepeatedLabels() throws Exception {
        String label = "Group <A> & B";
        var terms = Files.writeString(dir.resolve("terms.tsv"), "term\tlabel\nC\t" + label
                + "\nA\t" + label + "\nB\tRemaining\n");
        Path out = run(0, GENERIC, "--terms", terms.toString());
        var plot = rows(out);
        order(plot, "C", "A", "B");
        assertEquals(List.of(label, label, "Remaining"), plot.stream().map(r -> r.get("label")).toList());
        check(plot.get(0), "y", 2);
        check(plot.get(1), "y", 2);
        check(plot.get(2), "y", 1);
        var factory = DocumentBuilderFactory.newInstance();
        factory.setNamespaceAware(true);
        var svg = factory.newDocumentBuilder().parse(out.resolve("plot.svg").toFile()).getDocumentElement();
        assertEquals("svg", svg.getLocalName());
        assertTrue(svg.getTextContent().contains(label));
        assertEquals(0, svg.getElementsByTagName("A").getLength());
    }

    @Test void wgsUsesScriptOrderAndFirstTiedPatientExtremaInOneRow() throws IOException {
        var main = rows(run(0, WGS, "--profile", "wgs", "--view", "main"));
        order(main, "SampleTypeGland", "TissueAdenoma", "EscapeWeak", "EscapeYes", "Purity");
        assertEquals(List.of("Type=Gland", "Tissue=Adenoma", "Potential escape", "Escape", "Purity"),
                main.stream().map(r -> r.get("label")).toList());
        var dir = run(0, WGS, "--profile", "wgs");
        assertTrue(Files.readString(dir.resolve("plot.svg")).contains(">Patient (min/max)</text>"));
        var range = rows(dir);
        order(range, "SampleTypeGland", "TissueAdenoma", "EscapeWeak", "EscapeYes", "Purity",
                "Patient=C902", "Patient=C901");
        check(range.get(0), "y", 6);
        check(range.get(4), "y", 2);
        for (var row : range.subList(5, 7)) {
            assertEquals("Patient (min/max)", row.get("label"));
            check(row, "y", 1);
        }
        check(range.get(5), "estimate", -.75);
        check(range.get(6), "estimate", 1.5);
    }

    @Test void ffpeUsesDistinctTermsAndFullViewPreservesInputOrder() throws IOException {
        var main = rows(run(0, FFPE, "--profile", "ffpe", "--view", "main"));
        order(main, "SampleTypenode", "SampleTypeinvasive", "Purity");
        assertEquals(List.of("Type=Node", "Type=Invasive", "Purity"),
                main.stream().map(r -> r.get("label")).toList());
        var range = rows(run(0, FFPE, "--profile", "ffpe", "--view", "range"));
        order(range, "SampleTypenode", "SampleTypeinvasive", "Purity", "Patient=C502", "Patient=C501");
        check(range.get(3), "y", 1);
        check(range.get(4), "y", 1);
        var full = rows(run(0, FFPE, "--profile", "ffpe", "--view", "full"));
        order(full, "Purity", "Patient=C501", "SampleTypeinvasive", "SampleTypenode", "Patient=C502");
        check(full.get(0), "y", 5);
        check(full.get(4), "y", 1);
    }

    @Test void missingFileSkipsAndEmptyOrIncompleteTablesFail() throws IOException {
        run(3, null);
        run(2, HEADER);
        run(2, HEADER + "(Intercept)\t0\t.1\nIntercept\t1\t.1\n");
        run(2, "term\testimate\nx\t.1\n");
        run(2, WGS.replace("EscapeWeak", "absent"), "--profile", "wgs", "--view", "main");
        run(2, FFPE.replace("SampleTypenode", "absent"), "--profile", "ffpe");
    }

    @Test void duplicateTermsAndAmbiguousSelectionsFail() throws IOException {
        run(2, GENERIC + "B\t.4\t.3\n");
        var terms = Files.writeString(dir.resolve("terms.tsv"), "term\tlabel\nA\tFirst\nB\tSecond\n");
        run(2, GENERIC, "--terms", terms.toString(), "--omit", "C");
        run(2, GENERIC.replace("B\t.5", "absent\t.5"), "--terms", terms.toString());
        run(2, GENERIC + "A\t.6\t.2\n", "--terms", terms.toString());
        Files.writeString(terms, "term\tlabel\nB\tFirst\nB\tSecond\n");
        run(2, GENERIC, "--terms", terms.toString());
    }

    @Test void invalidEstimatesErrorsAndLevelsNeverPublishPartialPlots() throws IOException {
        for (String bad : List.of("0", "-1", "Infinity", "NaN", "NA"))
            run(2, GENERIC + "X\t.1\t" + bad + "\n");
        for (String bad : List.of("-Infinity", "NaN", "oops"))
            run(2, GENERIC + "X\t" + bad + "\t.1\n");
        for (String bad : List.of("0", "1", "1.5", "NaN"))
            run(2, GENERIC, "--level", bad);
    }

    @Test void studyProfilesDisallowGenericOverrides() throws IOException {
        var terms = Files.writeString(dir.resolve("terms.tsv"), "term\tlabel\nPurity\tPurity\n");
        run(2, WGS, "--profile", "wgs", "--terms", terms.toString());
        run(2, WGS, "--profile", "wgs", "--omit", "EscapeWeak");
        run(2, WGS, "--profile", "wgs", "--exp", "true");
        run(2, FFPE, "--profile", "ffpe", "--level", "0.90");
        run(2, FFPE, "--profile", "ffpe", "--view", "other");
        run(2, GENERIC, "--profile", "other");
    }
}
