/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.*;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class ArchaealRnaCliTest {
    @TempDir Path dir;
    String launch(int expected,String... args) {
        var data=new ByteArrayOutputStream();
        try (var p=new PrintStream(data,true,UTF_8)) {
            assertEquals(expected,ArchaealRnaCli.run(args,p,p),data.toString(UTF_8));
        }
        return data.toString(UTF_8);
    }
    Path file(String name,String text) throws IOException {
        return Files.writeString(dir.resolve(name),text);
    }
    Path genome() throws IOException {return file("genome.fa",">A label\n"+"ACGT".repeat(200)+"\n");}
    Path output() {return dir.resolve("result");}

    @Test void mixedTypes() throws IOException {
        var table=file("trna.tsv","Sequence\t\ttRNA\tBounds\ttRNA\tAnti\tIntron Bounds\tInf\t\n"
                +"Name\ttRNA #\tBegin\tEnd\tType\tCodon\tBegin\tEnd\tScore\tNote\n"
                +"--------\t------\t-----\t------\t----\t-----\t-----\t----\t------\t------\n"
                +"A \t1\t1\t78\tIle2\tCAT\t0\t0\t72.5\t\n"
                +"A \t2\t100\t180\tIle\tTAT\t0\t0\t72.5\t\n"
                +"A \t3\t300\t214\tUndet\tNNN\t0\t0\t66.0\t\n"
                +"A \t4\t350\t430\tMet\tCAT\t0\t0\t25.0\tpseudo\n");
        var gff=file("rrna.gff","##gff-version 3\nA\tbarrnap:0.9\trRNA\t510\t621\t6.4e-08\t-\t.\t"
                +"Name=5S_rRNA;product=5S ribosomal RNA\n");
        String out=launch(0,"count","--genome",genome().toString(),"--out",output().toString(),
                "--rrna",gff.toString(),"--trna",table.toString());
        assertTrue(out.contains("MIMAG"));
        assertEquals("1\t0\t0\t0\t0\t0\t4\t1\t4\t3\t3\t2\t1",Files.readAllLines(output().resolve("counts.tsv")).get(1));
        assertTrue(Files.readString(output().resolve("types.tsv")).contains("Met\t1\t0\tMet"));
        assertTrue(Files.readString(output().resolve("trna-hits.tsv")).contains("214\t300\t-\tUndet"));
        assertFalse(Files.exists(output().resolve("input.fa")));
        assertTrue(Files.readString(output().resolve("manifest.yaml")).contains("input_sha256"));
    }

    @ParameterizedTest @ValueSource(strings={"--trna","--rrna"})
    void absentVsZero(String opt) throws IOException {
        var table=file("empty",opt.equals("--trna")?"":"##gff-version 3\n");
        var msg=launch(0,"count","--out",output().toString(),opt,table.toString(),"--genome",genome().toString());
        String[] v=Files.readAllLines(output().resolve("counts.tsv")).get(1).split("\t");
        assertEquals(opt.equals("--trna")?"NA":"0",v[0]);
        assertEquals(opt.equals("--trna")?"0":"NA",v[6]);
        assertTrue(msg.contains("NA means"));
    }

    @Test void gzipAndCase() throws IOException {
        Path input=dir.resolve("assembly.fa.gz");
        try(var o=new GZIPOutputStream(Files.newOutputStream(input))) {
            o.write(">Aa anything\nAcgT\nns\n>C\ntgy\n".getBytes(UTF_8));
        }
        assertEquals(Map.of("Aa",6L,"C",3L),ArchaealRnaCli.genome(input,dir.resolve("out.fa")));
    }

    @ParameterizedTest @ValueSource(strings={"",">A\n","A\n",">A\nGT\n>A\nAC\n","> A\nACT\n",
            ">X\nAG U\n",">A\nG?A\n",">X\n>N\nAA\n",">id\nA-C\n",">a;echo\nA\n",">x\nN\n\n"})
    void invalidAssembly(String text) throws IOException {
        assertThrows(IOException.class,()->ArchaealRnaCli.genome(file("bad",text),dir.resolve("out")));
    }

    @ParameterizedTest @ValueSource(strings={"Ile","Ile2","Val","Met","iMet","fMet","Undet","Sup","SeC","Ala"})
    void normalizedNames(String type) {
        String expected=switch (type) {
            case "Ile2"->"Ile";
            case "fMet","iMet"->"Met";
            case "SeC","Sup","Undet"->"NA";
            default->type;
        };
        assertEquals(expected,ArchaealRnaCli.canonical(type));
    }

    @Test void skipAndFail() throws IOException {
        var f=genome().toString();
        String err=launch(3,"run","--genome",f,"--runtime",dir.resolve("missing").toString(),"--out",output().toString());
        assertTrue(err.contains("SKIP3"));
        assertFalse(Files.exists(output().resolve("counts.tsv")));
        Path bad=dir.resolve("bad");
        err=launch(2,"count","--genome",f,"--rrna",f,"--out",bad.toString());
        assertTrue(err.contains("FAIL2"));
        assertTrue(Files.readString(bad.resolve("analysis-status.json")).contains("failed"));
        assertFalse(Files.exists(bad.resolve("staging")));
        assertFalse(Files.exists(bad.resolve("counts.tsv")));
        assertTrue(launch(2,"count","--genome",f,"--out",output().toString()).contains("FAIL2"));
    }

    @Test void logEvidence() throws IOException {
        String t="tRNAscan-SE v.2.0.9\nSearch Mode:    Archaeal\n/x/TRNAinf-arch.cm\n/x/TRNAinf-arch-SeC.cm\n";
        String r="[barrnap] This is barrnap 0.9\nUsing database: /x/arc.hmm\nScanning input.fa for arc rRNA genes\n"
                +"Found 3 ribosomal RNA features.\n[barrnap] Done.\n";
        ArchaealRnaCli.validateLog(t,false,1);
        ArchaealRnaCli.validateLog(t+"No tRNAs found.",false,0);
        ArchaealRnaCli.validateLog(r,true,3);
        assertThrows(IOException.class,()->ArchaealRnaCli.validateLog(r,true,2));
        assertThrows(IOException.class,()->ArchaealRnaCli.validateLog(r+"failed",true,3));
        assertThrows(IOException.class,()->ArchaealRnaCli.validateLog(t,false,0));
        assertThrows(IOException.class,()->ArchaealRnaCli.validateLog(t+"No tRNAs found.",false,1));
        assertThrows(IOException.class,()->ArchaealRnaCli.validateLog(t.replace("Archaeal","Bacterial"),false,1));
        assertThrows(IOException.class,()->ArchaealRnaCli.validateLog(r.replace("arc.hmm","bac.hmm"),true,3));
    }
}
