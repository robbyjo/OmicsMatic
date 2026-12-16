/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class StudyHeritabilityTest {
    @TempDir Path tmp;
    private Path dest, input, grms;

    private static int sign(int i, int bit) { return (i & bit)==0 ? -1 : 1; }

    @BeforeEach void example() throws IOException {
        grms = Files.writeString(tmp.resolve("strata.tsv"),"name\tprefix\nA\ta\nB\tb\n");
        var text = new StringBuilder("id\ty\tone\n");
        for (int i=0; i<8; i++) text.append("p").append(i).append("\t")
                .append(10+2*sign(i,1)+3*sign(i,2)+sign(i,4)).append("\t1\n");
        input = Files.writeString(tmp.resolve("trait.tsv"),text);
        matrix("a",1,8,false);
        matrix("b",2,9,true);
    }

    private void matrix(String name,int bit,int n,boolean reverse) throws IOException {
        try (var stream = new DataOutputStream(Files.newOutputStream(tmp.resolve(name+".grm.bin")));
             var ids = Files.newBufferedWriter(tmp.resolve(name+".grm.iid"))) {
            stream.writeInt(Integer.reverseBytes(n));
            stream.writeInt(Integer.reverseBytes(Float.floatToIntBits(10)));
            for (int j=0; j<n; j++) {
                int jj = reverse ? n-1-j : j;
                ids.write("p"+jj+"\n");
                for (int i=j; i<n; i++) {
                    int ii = reverse ? n-1-i : i;
                    float v = 10*sign(ii,bit)*sign(jj,bit);
                    stream.writeInt(Integer.reverseBytes(Float.floatToIntBits(v)));
                }
            }
        }
    }

    private void check(String mode,int expected,String... extra) throws IOException {
        dest = tmp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of(mode,"--input",input.toString(),"--outcome","y",
                "--grms",grms.toString(),"--out",dest.toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected,StudyStatsCli.run(args.toArray(String[]::new),log,log),bytes.toString());
        }
        assertEquals(expected==0,Files.exists(dest.resolve("results.tsv")));
        if (expected!=0) assertTrue(bytes.toString().contains(expected==3 ? "SKIP3" : "FAIL2"));
    }

    @Test void orthogonalStrataWithReorderedIdsAndSuperset() throws IOException {
        // Two rank-one kernels with eigenvalue 8, leaving five residual contrasts of total SS=8.
        for (String mode : List.of("he","greml-ldms")) {
            check(mode,0);
            var rows = Files.readAllLines(dest.resolve("results.tsv"));
            double[] expected = {3.8,8.8,1.6,12.6};
            for (int j=0; j<4; j++) {
                String[] fields = rows.get(j+1).split("\t");
                assertEquals(expected[j],Double.parseDouble(fields[1]),1e-7);
                assertEquals(expected[j]/14.2,Double.parseDouble(fields[3]),1e-7);
                assertTrue(Double.parseDouble(fields[2])>0);
                if (mode.equals("he")) assertEquals("1",fields[5]);
            }
            assertEquals(10,Files.readAllLines(dest.resolve("covariance.tsv")).size());
        }
    }

    @Test void negativeEstimatesAreRetained() throws IOException {
        var text = new StringBuilder("id\ty\n");
        for (int i=0; i<8; i++) text.append("p").append(i).append("\t")
                .append(sign(i,1)+3*sign(i,4)).append("\n");
        Files.writeString(input,text);
        check("he",0);
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("negative"));
        assertTrue(Double.parseDouble(Files.readAllLines(dest.resolve("results.tsv")).get(2).split("\t")[1])<0);
    }

    @Test void duplicateAndUnmatchedIds() throws IOException {
        Path ids = tmp.resolve("a.grm.iid");
        String s = Files.readString(ids);
        Files.writeString(ids,s.replace("p0","p1"));
        check("he",2);
        Files.writeString(ids,s.replace("p0","absent"));
        check("he",2);
        Files.writeString(ids,s);
        Files.writeString(input,"p0\t3\t1\n",StandardOpenOption.APPEND);
        check("he",2);
    }

    @Test void malformedAndMissingBinary() throws IOException {
        Files.write(tmp.resolve("b.grm.bin"),new byte[]{1,2,3,4,5,6,7,8});
        check("he",2);
        Files.delete(tmp.resolve("b.grm.bin"));
        check("he",3);
    }

    @Test void nonidentifiableDesign() throws IOException {
        check("he",2,"--adjust","one");
        matrix("b",1,8,false);
        check("greml-ldms",2);
        matrix("b",1,9,true);
        check("he",2);
    }

    @Test void explicitSingleStratum() throws IOException {
        Files.writeString(grms,"name\tprefix\nA\ta\n");
        check("he",0);
        check("greml-ldms",2);
    }

    @Test void runtimeChecks() throws IOException {
        check("mph-original",2,"--release","1.0","--binary",input.toString());
        check("mph-original",3,"--release","0.54.0","--binary",tmp.resolve("absent").toString());
        check("mph-original",3,"--release","0.53.2","--binary",input.toString());
    }
}
