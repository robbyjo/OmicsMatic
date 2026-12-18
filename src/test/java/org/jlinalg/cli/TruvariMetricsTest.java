/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class TruvariMetricsTest {
    @TempDir Path tmp;
    private static final String HEADER = "TP-base\tTP-comp\tFN\tFP\tprecision\trecall\tf1\n";
    private static final String ASYMMETRIC = """
            {
              "TP-base": 3, "TP-comp": 1, "FN": 1, "FP": 1,
              "precision": 0.5, "recall": 0.75, "f1": 0.6,
              "base cnt": 4, "comp cnt": 2,
              "gt_matrix": {"(0, 1)": {"(1, 1)": 3}},
              "weighted": {"size": {"precision": 0.123, "recall": 0.8, "f1": 0.2}}
            }
            """;

    private boolean run(String json) throws IOException {
        return TruvariMetrics.summarize(Files.writeString(tmp.resolve("summary.json"),json),
                tmp.resolve("metrics.tsv"));
    }

    private String output() throws IOException { return Files.readString(tmp.resolve("metrics.tsv")); }

    @Test void asymmetricCountsIgnoreNestedScores() throws IOException {
        assertTrue(run(ASYMMETRIC));
        assertEquals(HEADER+"3\t1\t1\t1\t0.5\t0.75\t0.6\n",output());
        assertEquals(ASYMMETRIC,Files.readString(tmp.resolve("summary.json")));
    }

    @Test void preservesExistingTable() throws IOException {
        Files.writeString(tmp.resolve("metrics.tsv"),"keep");
        assertThrows(IOException.class,()->run(ASYMMETRIC));
        assertEquals("keep",output());
    }

    @ParameterizedTest @ValueSource(strings={"0,0,0,0","0,2,0,1","4,0,2,0"})
    void eitherEmptySetSuppressesAllMetrics(String counts) throws IOException {
        String[] v = counts.split(",");
        assertFalse(run("""
                {"TP-base":%s,"TP-comp":%s,"FN":%s,"FP":%s,"precision":null,"recall":null,"f1":null}
                """.formatted((Object[])v)));
        assertEquals(HEADER+counts.replace(',','\t')+"\tNA\tNA\tNA\n",output());
    }

    @Test void bothRatesZeroSuppressOnlyF1() throws IOException {
        assertFalse(run("""
                {"TP-base":0,"TP-comp":0,"FN":3,"FP":4,"precision":0.0,"recall":0.0,"f1":null}
                """));
        assertEquals(HEADER+"0\t0\t3\t4\t0.0\t0.0\tNA\n",output());
    }

    @Test void zeroPrecisionCanHaveDefinedF1() throws IOException {
        assertTrue(run("""
                {"TP-base":1,"TP-comp":0,"FN":0,"FP":1,"precision":0,"recall":1,"f1":0.0}
                """));
        assertEquals(HEADER+"1\t0\t0\t1\t0.0\t1.0\t0.0\n",output());
    }

    @Test void oneCallDifferenceAboveDoubleIntegerPrecision() throws IOException {
        assertTrue(run("""
                {"TP-base":9007199254740992,"TP-comp":9007199254740992,"FN":1,"FP":1,
                 "precision":0.9999999999999999,"recall":0.9999999999999999,"f1":0.9999999999999999}
                """));
    }

    @ParameterizedTest
    @ValueSource(strings={
            "\"TP-base\": -1", "\"TP-base\": 3.0", "\"TP-base\": \"3\"", "\"TP-base\": true",
            "\"TP-base\": null", "\"TP-base\": 9223372036854775807", "\"TP-base\": 3, \"TP-base\": 3",
            "\"TP-comp\": 1", "\"TP-BASE\": 3", "\"other\": 3"
    })
    void rejectsMissingDuplicateOrInvalidCount(String replacement) {
        reject(ASYMMETRIC.replace("\"TP-base\": 3",replacement));
    }

    @ParameterizedTest @ValueSource(strings={"null","0.6000000000000001","0.59","\"0.6\"","true",
            "NaN","1e999","Infinity","[]","{}"})
    void rejectsInvalidOrTamperedF1(String replacement) {
        reject(ASYMMETRIC.replace("\"f1\": 0.6","\"f1\": "+replacement));
    }

    @Test void rejectsZeroInsteadOfUndefined() {
        reject("""
                {"TP-base":0,"TP-comp":0,"FN":2,"FP":4,"precision":0.0,"recall":0.0,"f1":0.0}
                """);
    }

    @Test void checksBothDenominatorsAndEachReportedMetric() {
        reject(ASYMMETRIC.replace("\"base cnt\": 4","\"base cnt\": 3"));
        reject(ASYMMETRIC.replace("\"comp cnt\": 2","\"comp cnt\": 4"));
        reject(ASYMMETRIC.replace("0.75","0.5"));
        reject(ASYMMETRIC.replace("0.5","0.75"));
        reject(ASYMMETRIC.replace("\"f1\": 0.6,",""));
        reject(ASYMMETRIC.replace("\"precision\": 0.5,",""));
        reject(ASYMMETRIC.replace("\"recall\": 0.75,",""));
    }

    @Test void invalidJsonAndDuplicateNestedKeys() {
        reject(ASYMMETRIC+"{}");
        reject("["+ASYMMETRIC+"]");
        reject(ASYMMETRIC.replace("0.123","NaN"));
        reject(ASYMMETRIC.replace("0.123","0.123, \"precision\": 1"));
    }

    private void reject(String json) {
        assertThrows(IOException.class,()->run(json));
        assertFalse(Files.exists(tmp.resolve("metrics.tsv")));
    }
}
