/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class MgatkCliTest {
    @TempDir Path dir;
    static final String QC = "barcode\tfeatures\tmitochondrial_percent\n";
    static final String HEAD = "barcode\tposition\tA_forward\tA_reverse\tC_forward\tC_reverse\tG_forward\tG_reverse\tT_forward\tT_reverse\n";
    static final String SAM = "@HD\tVN:1.6\n@SQ\tSN:chrM\tLN:16569\n";

    Path file(String name, String text) throws IOException {
        return Files.writeString(dir.resolve(name),text);
    }

    Path invoke(int expected, String qc, String... args) throws Exception {
        var dest = dir.resolve(UUID.randomUUID().toString());
        var options = new ArrayList<>(List.of("mgatk","--cells",file("qc",QC+qc).toString(),"--out",dest.toString()));
        options.addAll(List.of(args));
        var bytes = new ByteArrayOutputStream();
        var stream = new PrintStream(bytes);
        assertEquals(expected,MitoHpcCli.run(options.toArray(String[]::new),stream,stream),bytes::toString);
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        if (expected != 0) {
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(expected==3 ? "SKIP3" : "FAIL2"));
            for (String file : List.of("cells.tsv","counts.tsv","associations.tsv","summary.tsv","work"))
                assertFalse(Files.exists(dest.resolve(file)));
        }
        return dest;
    }

    @Test void separateDepthFromDenominator() throws Exception {
        var input = file("counts",HEAD+"a\t1227\t2\t3\t1\t0\t10\t10\t0\t0\nb\t1227\t0\t0\t20\t6\t0\t0\t0\t0\n");
        var path = invoke(0,"a\t1000\t5\nb\t7000\t0\n","--counts",input.toString());
        var text = Files.readString(path.resolve("cells.tsv"));
        assertTrue(text.contains("a\t1000\t5.0\t26\t20\t5\t1\t0.2\tNA\tNA\tNA\tPASS"));
        assertTrue(text.contains("NO_REF_ALT"));
        assertTrue(Files.readString(path.resolve("WARNINGS.md")).contains("other alleles"));
    }

    @Test void publishedAndScriptBoundaries() throws Exception {
        String qc = "a\t1000\t5\nb\t1001\t4\nc\t7000\t0\nd\t6000\t10\ne\t2000\t4\n";
        var data = file("af","barcode\tdepth\th1227\na\t26\t0.1\nb\t25\t0.4\nc\t249\t0.9\nd\t200\t0.8\ne\t250\t0.5\n");
        for (var profile : List.of("methods","143b","hek293")) {
            var dest = invoke(0,qc,"--frequencies",data.toString(),"--profile",profile);
            var retained = Files.readAllLines(dest.resolve("cells.tsv")).stream()
                    .filter(line -> line.endsWith("\tPASS")).map(s -> s.substring(0,1)).toList();
            assertEquals(switch (profile) {
                case "methods" -> List.of("a","c");
                case "143b" -> List.of("b");
                default -> List.of("b","d");
            },retained);
            assertFalse(Files.exists(dest.resolve("counts.tsv")));
        }
    }

    @Test void strictGatesAndOverlapTies() throws Exception {
        var data = file("aln.sam",SAM+"q\t0\tchrM\t1227\t41\t1M\t*\t0\t0\tG\tI\tCB:Z:a\n"
                +"q\t16\tchrM\t1227\t41\t1M\t*\t0\t0\tA\tI\tCB:Z:a\n"
                +"x\t16\tchrM\t1227\t40\t1M\t*\t0\t0\tT\tI\tCB:Z:a\n"
                +"x\t0\tchrM\t1227\t41\t1M\t*\t0\t0\tC\t5\tCB:Z:a\n");
        for (boolean overlap : List.of(true,false)) {
            var dest = invoke(0,"a\t2000\t4\n","--input",data.toString(),"--map-quality","40",
                    "--base-quality","20","--overlap",Boolean.toString(overlap));
            assertEquals("a\t1227\t0\t1\t0\t0\t"+(overlap?0:1)+"\t0\t0\t0",
                    Files.readAllLines(dest.resolve("counts.tsv")).get(1));
        }
    }

    @Test void strictAndInclusiveSplits() throws Exception {
        StringBuilder qc = new StringBuilder(), freq = new StringBuilder("barcode\tdepth\th1227\n");
        StringBuilder genes = new StringBuilder("gene"), data = new StringBuilder("\ng");
        for (int i=0; i<=200; i++) {
            qc.append("a"+i+"\t2500\t1\n");
            freq.append("a"+i+"\t100\t"+(i/200.0)+"\n");
            genes.append("\ta"+i);
            data.append("\t"+(i%9+1));
        }
        for (var profile : List.of("methods","143b")) {
            var dest = invoke(0,qc.toString(),"--frequencies",file("freq",freq.toString()).toString(),
                    "--expression",file("expr",genes.toString()+data+"\n").toString(),"--profile",profile);
            var fields = Files.readAllLines(dest.resolve("thresholds.tsv")).get(5).split("\t");
            assertEquals(profile.equals("methods") ? "100" : "89",fields[2]);
            assertEquals(profile.equals("methods") ? "100" : "101",fields[6]);
        }
    }

    @ParameterizedTest @ValueSource(strings={"missing","negative","duplicate","unlisted","expression","options","order"})
    void transactions(String example) throws Exception {
        String row = "a\t1227\t10\t10\t0\t0\t10\t10\t0\t0\n";
        String qc = "a\t5000\t1\n";
        var data = file("data",HEAD+row);
        switch (example) {
            case "missing" -> invoke(3,qc,"--input",dir.resolve("missing.bam").toString());
            case "negative" -> invoke(2,qc,"--counts",file("negative",HEAD+row.replace("10","-1")).toString());
            case "duplicate" -> invoke(2,qc,"--counts",file("dup",HEAD+row+row).toString());
            case "unlisted" -> invoke(2,"b\t5000\t1\n","--counts",data.toString());
            case "expression" -> invoke(2,qc,"--counts",data.toString(),"--expression",file("e","gene\tb\ng\t3\n").toString());
            case "options" -> invoke(2,qc,"--counts",data.toString(),"--tag","CB");
            case "order" -> {
                String suffix = "\t0\tchrM\t1227\t41\t1M\t*\t0\t0\tG\tI\tCB:Z:a\n";
                invoke(2,qc,"--input",file("err.sam",SAM+"z"+suffix+"a"+suffix).toString(),"--overlap","true");
            }
        }
    }
}
