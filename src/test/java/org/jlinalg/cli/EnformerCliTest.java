/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class EnformerCliTest {
    private static final String HEADER = "ref_1\tref_2\tref_3\tref_4\talt_1\talt_2\talt_3\talt_4\n";
    private static final String ONES = "1\t1\t1\t1";
    private static String four(String value) { return (value+"\t").repeat(3)+value; }
    private static String pair(String a, String b) { return four(a)+"\t"+four(b)+"\n"; }
    @TempDir Path tmp;

    private String read(String name) throws Exception {
        return Files.readString(tmp.resolve("out").resolve(name)).replace("\r\n","\n");
    }

    private void invoke(int code, String operation, String text) throws Exception {
        Path input = tmp.resolve("numbers.tsv.gz"), out = tmp.resolve("out");
        if (text!=null) {
            try (var stream = new GZIPOutputStream(Files.newOutputStream(input))) {
                stream.write(text.getBytes(StandardCharsets.UTF_8));
            }
        }
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(code,EnformerCli.run(new String[]{operation,"--input",input.toString(),
                    "--out",out.toString()},log,log),bytes.toString());
        }
        assertTrue(Files.exists(out.resolve("manifest.yaml")));
        assertTrue(read("analysis-status.json").contains("\"exit_code\":"+code));
        if (code!=0) {
            String tag = code==2 ? "FAIL2" : "SKIP3";
            assertTrue(read("WARNINGS.md").contains(tag));
            assertTrue(bytes.toString().contains(tag));
            assertFalse(Files.exists(out.resolve("summary.tsv")));
            assertFalse(Files.exists(out.resolve("effects.tsv")));
        }
    }

    @Test void averageBeforeTakingRatio() throws Exception {
        invoke(0,"effects",HEADER+"1\t1\t2\t4\t0\t0\t0\t16\n"+pair("2","1")+pair("8","8"));
        var output=read("effects.tsv").lines().toList();
        assertEquals("1\t2\t4\t2\t1.0\tfinite",output.get(1));
        assertEquals("2\t2\t1\t-1\t-1.0\tfinite",output.get(2));
        assertEquals("3\t8\t8\t0\t0.0\tfinite",output.get(3));
        assertTrue(read("summary.tsv").endsWith("3\t3\t0\t2\t0\t2\t0\n"));
    }

    @Test void zeroMeansRemainUnresolved() throws Exception {
        invoke(0,"effects",HEADER+pair("0","1")+pair("1","0")+pair("0","0"));
        String output=read("effects.tsv");
        for (String s : new String[]{"zero_reference","zero_alternate","both_zero"})
            assertTrue(output.contains("\tNA\t"+s+"\n"));
        assertTrue(read("WARNINGS.md").contains("No pseudocount"));
        assertTrue(read("summary.tsv").endsWith("3\t0\t3\t0\t0\t0\t0\n"));
    }

    @Test void stableContrasts() throws Exception {
        invoke(0,"effects",HEADER+pair("1e300","1e-300")+pair("1e-300","1e300")
                +pair("1","1.000000000000000001")+pair("1.7e308","1e308"));
        var values=read("effects.tsv").lines().skip(1)
                .mapToDouble(s->Double.parseDouble(s.split("\t")[4])).toArray();
        assertEquals(-600*Math.log(10)/Math.log(2),values[0],1e-12);
        assertEquals(-values[0],values[1],1e-12);
        assertEquals(1e-18/Math.log(2),values[2],1e-33);
        assertEquals(-Math.log(1.7)/Math.log(2),values[3],1e-15);
    }

    @Test void strictPublishedBoundsAndSeparateExactTies() throws Exception {
        invoke(0,"audit","log2fc\n0\n0.05\n-0.05\n0.1\n-1.00e-01\n0.100000000000000001\n"
                +"-0.099999999999999999\n-.22\n");
        assertTrue(read("summary.tsv").endsWith("8\t8\t0\t5\t2\t2\t2\n"));
        assertTrue(read("WARNINGS.md").contains("unrounded"));
        assertFalse(Files.exists(tmp.resolve("out/effects.tsv")));
    }

    @ParameterizedTest @ValueSource(strings={"effects","audit"})
    void unavailable(String operation) throws Exception { invoke(3,operation,null); }

    @ParameterizedTest @ValueSource(strings={"-1","NaN","NA","Inf","1E500","1E-510","1;1","1f","0x1.2p3"," "})
    void malformedBinLeavesNoPartialResults(String bad) throws Exception {
        invoke(2,"effects",HEADER+pair("1","1")+ONES+"\t"+four(bad)+"\n");
    }

    @ParameterizedTest @ValueSource(strings={"log2fc\n","log2fc\nNaN\n","log2fc\tvalue\n1\t1\n",
            "log2fc\n1\t2\n","score\n1\n","log2fc\nNA\n","log2fc\n-1e400\n"})
    void rejectAudit(String bad) throws Exception { invoke(2,"audit",bad); }

    @Test void requireFourAndFour() throws Exception {
        invoke(2,"effects",HEADER+ONES+"\t1\t2\t3\n");
    }
    @Test void rejectExtraData() throws Exception {
        invoke(2,"effects",HEADER.stripTrailing()+"\tname\n"+ONES+"\t"+ONES+"\tA\n");
    }
}
