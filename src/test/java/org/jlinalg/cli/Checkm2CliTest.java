/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class Checkm2CliTest {
    @TempDir Path dir;
    private static final String HEADER="Name\tCompleteness\tContamination\tCompleteness_Model_Used"
            +"\tTranslation_Table_Used\tCoding_Density\tContig_N50\tAverage_Gene_Length\tGenome_Size"
            +"\tGC_Content\tTotal_Coding_Sequences\tTotal_Contigs\tMax_Contig_Length\tAdditional_Notes\n";
    private static final String ROW="X.1\t90.01\t4.99\tGradient Boost (General Model)\t11\t0.888\t99"
            +"\t300.0\t120\t0.4\t1\t2\t99\tNone\n";
    private static final String REF="bin\tCompleteness_CheckM2\tContamination_CheckM2\tTotal_Contigs"
            +"\tGenome_Size\tContig_N50\tMax_Contig_Length\nK\t90\t4.99\t2\t120\t99\t99\n";
    private static final String LOG="INFO: Running CheckM2 version 1.0.2\nINFO: CheckM2 finished successfully.\n";

    private String launch(int expected,String... args) {
        var data=new ByteArrayOutputStream();
        try (var p=new PrintStream(data,true,UTF_8)) {
            assertEquals(expected,Checkm2Cli.run(args,p,p),data.toString(UTF_8));
        }
        return data.toString(UTF_8);
    }
    private Path file(String name,String text) throws IOException {return Files.writeString(dir.resolve(name),text);}
    private Path out() {return dir.resolve("output");}

    @Test void exactJoin() throws IOException {
        String[] args={"report","--input",file("r",HEADER+ROW).toString(),"--out",out().toString(),
                "--reference",file("ref",REF).toString(),"--mapping",file("map","Name\tbin\nX.1\tK\n").toString()};
        String msg=launch(0,args);
        assertTrue(msg.contains("WARNING") && msg.contains("MIMAG"));
        assertTrue(Files.readString(out().resolve("comparison.tsv")).contains("X.1\tK\t90.01\t90\t0.01"));
        assertTrue(Files.readString(out().resolve("reference-summary.tsv")).contains("changed_strict_pair\t1"));
        var original=Files.readString(out().resolve("quality.tsv"));
        assertTrue(original.contains("None\ttrue"));
        assertTrue(Files.readString(out().resolve("manifest.yaml")).contains("input_sha256"));
        assertFalse(Files.exists(out().resolve("staging")));
        launch(2,args);
        assertEquals(original,Files.readString(out().resolve("quality.tsv")));
    }

    @Test void noReference() throws IOException {
        launch(0,"report","--input",file("r",HEADER+ROW).toString(),"--out",out().toString());
        assertFalse(Files.exists(out().resolve("comparison.tsv")));
        assertTrue(Files.readString(out().resolve("WARNINGS.md")).contains("Import cannot confirm"));
    }

    @ParameterizedTest @ValueSource(strings={"--reference","--mapping"})
    void rejectUnknownJoin(String key) throws IOException {
        String msg=launch(2,"report","--input",file("r",HEADER+ROW).toString(),"--out",out().toString(),
                key,file("table",REF).toString());
        assertTrue(msg.contains("FAIL2"));
        assertFalse(Files.exists(out().resolve("quality.tsv")));
        assertFalse(Files.exists(out().resolve("comparison.tsv")));
        assertTrue(Files.readString(out().resolve("analysis-status.json")).contains("failed"));
    }

    @Test void missingInstallation() throws IOException {
        var msg=launch(3,"run","--runtime",dir.resolve("absent").toString(),"--assemblies",dir.toString(),
                "--database",dir.resolve("db").toString(),"--out",out().toString());
        assertTrue(msg.contains("SKIP3"));
        assertTrue(Files.readString(out().resolve("analysis-status.json")).contains("skipped"));
        assertFalse(Files.exists(out().resolve("quality.tsv")));
    }

    @Test void missingReport() {
        assertTrue(launch(3,"report","--input",dir.resolve("absent").toString(),
                "--out",out().toString()).contains("SKIP3"));
    }

    @Test void options() {
        assertTrue(launch(0,"--help").contains("1.0.2"));
        assertTrue(launch(0,"run","--help").contains("SKIP3"));
        launch(2,"bad");
        launch(2,"report","--input","test","--runtime","xx");
        launch(2,"report","--input","test","--input","test","--out","x");
        launch(2,"run","--assemblies","aa");
    }

    @Test void lengthWeightedMedian() throws IOException {
        assertEquals(new Checkm2Runtime.Size(12,3,6,5),Checkm2Runtime.size(List.of(2L,6L,4L)));
        assertEquals(new Checkm2Runtime.Size(10,3,5,4),Checkm2Runtime.size(List.of(3L,5L,2L)));
        assertEquals(6L,Checkm2Runtime.size(List.of(6L,3L,2L)).n50());
        assertEquals(9_000_000_000L,Checkm2Runtime.size(List.of(9_000_000_000L)).n50());
        assertThrows(IOException.class,()->Checkm2Runtime.size(List.of()));
        assertThrows(ArithmeticException.class,()->Checkm2Runtime.size(List.of(Long.MAX_VALUE,1L)));
    }

    @Test void assemblyInputs() throws IOException {
        assertThrows(IOException.class,()->Checkm2Runtime.inputs(dir));
        file("GCA_01.1.fna.gz","1");
        file("b-1.fa","2");
        file("c.fasta","3");
        assertEquals(List.of("GCA_01.1","b-1","c"),new ArrayList<>(Checkm2Runtime.inputs(dir).keySet()));
        file("b-1.fna","4");
        assertThrows(IOException.class,()->Checkm2Runtime.inputs(dir));
    }

    @ParameterizedTest @ValueSource(strings={"wrong.txt","space in id.fa","-a.fna","a;bad.fa","x.fastq","x.fa.bz2"})
    void rejectUnexpectedFiles(String name) throws IOException {
        file(name,"x");
        assertThrows(IOException.class,()->Checkm2Runtime.inputs(dir));
    }

    @Test void refuseIncompleteOrFalseSuccess() throws IOException {
        var rows=Checkm2Reports.parse(file("r",HEADER+ROW),new ArrayList<>());
        var sz=new Checkm2Runtime.Size(120,2,99,99);
        var expected=Map.of("X.1",sz);
        Checkm2Runtime.validate(rows,expected,LOG);
        for (String s:List.of("","CheckM2 finished successfully.",LOG.replace("1.0.2","1.1.0"), LOG.replace("1.0.2","1.0.20"),
                LOG+"Traceback (most recent call last):",LOG+"[ERROR] missing", LOG+"ERROR: missing"))
            assertThrows(IOException.class,()->Checkm2Runtime.validate(rows,expected,s));
        assertThrows(IOException.class,()->Checkm2Runtime.validate(rows,Map.of("X.1",sz,"Y",sz),LOG));
        assertThrows(IOException.class,()->Checkm2Runtime.validate(rows,Map.of("X.2",sz),LOG));
        assertThrows(IOException.class,()->Checkm2Runtime.validate(rows,Map.of("X.1",new Checkm2Runtime.Size(120,2,99,88)),LOG));
    }
}
