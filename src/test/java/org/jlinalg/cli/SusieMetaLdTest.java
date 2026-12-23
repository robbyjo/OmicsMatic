/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class SusieMetaLdTest {
    @TempDir Path tmp;
    private int next;
    private static final String HEADER="variant_id chr pos effect other panel_id beta standard_error n1 n2\n";
    private static final String INPUT=HEADER+"vb 1 101 A G b -3 1 300 5\nva 1 100 C T a 1 .5 7 20\n";
    private static final String WEIGHTS="group cases controls\nL 3 3\nR 1 1\n";
    private static final String GROUPS="fid iid group\nF A L\nF B L\nF C L\nF D L\nF E R\nF F R\nF G R\nF H R\n";
    private static final String OPTIONS="--genome-build GRCh38 --study-n n1,n2 --chr 1 --center-bp 100 --radius-bp 10";

    private void put(String name,String text) throws IOException {
        Files.writeString(tmp.resolve(name),text.replace(' ','\t'));
    }

    private Path run(int expected,String variants,String groups,String weights,String opts) throws IOException {
        Files.writeString(tmp.resolve("panel.bim"),
                "1 a 0 100 C T\n1 b 0 101 G A\n1 c 0 110 T C\n1 d 0 109 C T\n1 e 0 90 A G\n");
        var fam=new StringBuilder();
        for (char c='A';c<='H';c++) fam.append("F ").append(c).append(" 0 0 1 -9\n");
        Files.writeString(tmp.resolve("panel.fam"),fam);
        // A1 counts give r(a,b) = +1 in L and -1 in R. b reports the opposite allele.
        Files.write(tmp.resolve("panel.bed"),new byte[]{108,27,1,-16,-16,-16,15,-52,-52,0,-16,-16,-15});
        put("summary",variants);
        put("samples",groups);
        put("weights",weights);
        Path dest=tmp.resolve("out"+ ++next);
        var args=new ArrayList<>(List.of("meta-ld","--input",tmp.resolve("summary").toString(),"--out",dest.toString(),
                "--bfile",tmp.resolve("panel").toString(),"--groups",tmp.resolve("samples").toString(),
                "--weights",tmp.resolve("weights").toString()));
        args.addAll(List.of(opts.split(" ")));
        var bytes=new ByteArrayOutputStream();
        try (var logs=new PrintStream(bytes)) {
            assertEquals(expected,SusieWorkflowCli.run(args.toArray(String[]::new),logs,logs),bytes::toString);
        }
        if (expected!=0) {
            assertTrue(bytes.toString().contains(expected==3 ? "SKIP3" : "FAIL2"),bytes::toString);
            assertFalse(Files.exists(dest.resolve("ld.tsv")));
            assertFalse(Files.exists(dest.resolve("variants.tsv")));
        }
        return dest;
    }

    @Test void countsSignsAndOrdering() throws IOException {
        var d=run(0,INPUT,GROUPS,WEIGHTS,OPTIONS);
        assertEquals(List.of("variant_id\tvb\tva","vb\t1.0\t-0.5","va\t-0.5\t1.0"),
                Files.readAllLines(d.resolve("ld.tsv")));
        assertEquals(List.of("variant_id\tz","vb\t-3.0","va\t2.0"),Files.readAllLines(d.resolve("variants.tsv")));
        assertTrue(Files.readString(d.resolve("weights.tsv")).contains("L\t4\t6.0\t0.75"));
        assertTrue(Files.readString(d.resolve("selection.tsv")).contains("vb\t101\tb\tKEPT\tOK\t-1"));
    }

    @Test void binaryWorksInRssDiagnostic() throws IOException {
        Path d=run(0,INPUT,GROUPS,"group effective_n\nR 3.75\nL 1.25\n",OPTIONS+" --ld-format plink2");
        Path matrix=d.resolve("ld.unphased.vcor1.bin");
        assertEquals(List.of("vb","va"),Files.readAllLines(Path.of(matrix+".vars")));
        var buf=ByteBuffer.wrap(Files.readAllBytes(matrix)).order(ByteOrder.LITTLE_ENDIAN);
        for (double x : new double[]{1,.5,.5,1}) assertEquals(x,buf.getDouble());
        var logs=new ByteArrayOutputStream();
        try (var stream=new PrintStream(logs)) {
            String[] args={"rss-diagnostic","--variants",d.resolve("variants.tsv").toString(),"--ld",matrix.toString(),
                    "--ld-format","plink2","--sample-size","1000","--out",tmp.resolve("diagnostic").toString()};
            assertEquals(0,SusieWorkflowCli.run(args,stream,stream),logs::toString);
        }
    }

    @Test void allCohortsAndInclusiveWindow() throws IOException {
        String table=INPUT+"vc 1 110 T C c 1 1 0 23\nvd 1 109 C T d 1 1 NA .\n"
                +"vk 1 111 T G . 1 1 1 1\nvq 2 100 T C . 1 1 2 2\n";
        Path dir=run(0,table,GROUPS,WEIGHTS,OPTIONS);
        var report=Files.readString(dir.resolve("selection.tsv"));
        assertTrue(report.contains("NOT_SHARED\tn1\t"));
        assertTrue(report.contains("NOT_SHARED\tn1,n2\t"));
        assertFalse(report.contains("vq"));
        assertFalse(report.contains("vk"));
    }

    @Test void halfBaseMidpointIsExact() throws IOException {
        String data=INPUT+"vc 1 110 T C c 1 1 2 23\nve 1 90 A G e 1 1 2 2\n";
        Path dir=run(0,data,GROUPS,WEIGHTS,OPTIONS.replace("bp 100","bp 100,101"));
        assertEquals(4,Files.readAllLines(dir.resolve("variants.tsv")).size());
        assertFalse(Files.readString(dir.resolve("selection.tsv")).contains("ve\t90"));
    }

    @Test void exclusionsAreExplicitAndGlobal() throws IOException {
        String extra="vd 1 109 C T d 1 1 1 1\nve 1 90 A G e 1 1 2 2\nvf 1 98 AG G . 1 1 3 4\n";
        run(2,INPUT+extra,GROUPS,WEIGHTS,OPTIONS);
        Path dir=run(0,INPUT+extra,GROUPS,WEIGHTS,OPTIONS+" --unusable exclude");
        String info=Files.readString(dir.resolve("selection.tsv"));
        for (String reason:List.of("L=CONSTANT","R=MISSING_CALLS","NO_PANEL_MATCH")) assertTrue(info.contains(reason));
        assertEquals(3,Files.readAllLines(dir.resolve("ld.tsv")).size());
        assertTrue(Files.exists(dir.resolve("WARNINGS.md")));
    }

    @Test void unusableStudyOrReferenceSkips() throws IOException {
        run(3,INPUT,GROUPS.replace("F H R\n","").replace("F G R\n","").replace("F F R\n",""),WEIGHTS,OPTIONS);
        run(3,INPUT.replace("300 5","0 5"),GROUPS,WEIGHTS,OPTIONS);
    }

    @ParameterizedTest @ValueSource(strings={"n1,n2:n1,n1","n1,n2:n1,beta","n1,n2:n1,bogus",
            "GRCh38:hg19","chr 1:chr 23","bp 100:bp 100,101,102","bp 10:bp -1"})
    void rejectInvalidSettings(String spec) throws IOException {
        var p=spec.split(":");
        run(2,INPUT,GROUPS,WEIGHTS,OPTIONS.replace(p[0],p[1]));
    }

    @ParameterizedTest @ValueSource(strings={"A G:G T","A G:A A","300 5:300 -1","300 5:300 5.1","101:102",
            "vb:va","G b:G a","G b:G absent","-3 1:-3 0","-3 1:NaN 1",
            "-3 1:1e-400 1","-3 1:1e-320 1e10"})
    void rejectInconsistentDataEvenWhenExcluding(String spec) throws IOException {
        var p=spec.split(":");
        run(2,INPUT.replace(p[0],p[1]),GROUPS,WEIGHTS,OPTIONS+" --unusable exclude");
    }

    @Test void rejectUnknownRepeatedOrUnweightedSamples() throws IOException {
        for(String key:List.of("F Z L","F B L","F A X"))
            run(2,INPUT,GROUPS.replace("F A L",key),WEIGHTS,OPTIONS);
        run(2,INPUT,GROUPS,WEIGHTS.replace("3 3","0 2"),OPTIONS);
        run(2,INPUT,GROUPS,"group effective_n\nL 1\nL 2\n",OPTIONS);
    }
}
