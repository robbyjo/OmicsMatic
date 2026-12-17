/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class SfairaCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream output=new ByteArrayOutputStream();
    static final String BASE="dataset_wise:\n  author: Jones, K.\n  year: 2022\n  doi_journal: 10.1038/nature22330\n"
            +"dataset_or_observation_wise:\n  bio_sample_obs_key: a*b\n  cell_type_obs_key: label\n  gm_obs_key: model\n";
    static final String OBS="cell\ta\tb\tlabel\tmodel\torganoid_age_days\nX\tone\ttwo\tA\tWT\t4\nY\tone\ttwo\tB\tV337M\t33\n";
    int call(String... args) {
        var s=new PrintStream(output);
        return SfairaCli.run(args,s,s);
    }
    int run(String yaml,String obs,String profile) throws IOException {
        Files.writeString(dir.resolve("set.yaml"),yaml);
        Files.writeString(dir.resolve("samples.tsv"),obs);
        var catalog=Files.writeString(dir.resolve("index.tsv"),"id\tyaml\tobs\tloader\nD\tset.yaml\tsamples.tsv\tready\n");
        return call("curate","--datasets",catalog.toString(),"--profile",profile,"--out",dir.resolve("out").toString());
    }
    @Test void help(){assertEquals(0,call("--help"));}
    @Test void badVerb(){assertEquals(2,call("clean"));}
    @Test void invalidProfile() throws Exception {assertEquals(2,run(BASE,OBS,"subset"));}
    @Test void wrongAge(){
        for(String s:List.of("-1","1.1","NaN","")) assertThrows(IOException.class,()->SfairaCli.age(s));
    }
    @Test void dayZero() throws Exception {assertEquals(0,SfairaCli.age("0"));}
    @Test void filterOrder(){
        assertEquals("gm_V337M",SfairaCli.exclusion("x","V337M","Estradiol",1));
        assertEquals("treatment",SfairaCli.exclusion("x","SUV_mutant","Androstanolone",1));
        assertEquals("gm_mutant",SfairaCli.exclusion("x","CHD8_mutant","unknown",1));
        assertEquals("",SfairaCli.exclusion("x","v337m","estradiol",4));
    }
    @Test void collision() throws Exception {assertEquals(2,run(BASE,OBS.replace("Y\t","X\t"),"hnoca"));}
    @Test void absentSourceKey() throws Exception {assertEquals(2,run(BASE,OBS.replace("label","wrong"),"hnoca"));}
    @Test void badKey() throws Exception {assertEquals(2,run(BASE+"  typo: foo\n",OBS,"standard"));}
    @Test void duplicateYaml() throws Exception {assertEquals(2,run(BASE+"  gm_obs_key: a\n",OBS,"standard"));}
    @Test void duplicateMap() throws Exception {
        Files.writeString(dir.resolve("set_cell_type.tsv"),"source\ttarget\nA\tred\nA\tblue\n");
        assertEquals(2,run(BASE,OBS,"standard"));
    }
    @Test void requireAge() throws Exception {
        assertEquals(2,run(BASE,OBS.replace("organoid_age_days","age"),"hnoca"));
        assertFalse(Files.exists(dir.resolve("out/observations.tsv")));
    }
    @Test void noSelection() throws Exception {assertEquals(2,run(BASE.replace("nature22330","notselected"),OBS,"hnoca"));}
    @Test void missingFile(){
        assertEquals(3,call("curate","--datasets",dir.resolve("absent.tsv").toString(),"--profile","hnoca",
                "--out",dir.resolve("out").toString()));
        assertTrue(output.toString().contains("SKIP3"));
    }
    @Test void standard() throws Exception {
        assertEquals(0,run(BASE,OBS,"standard"),output.toString());
        assertEquals(3,Files.readAllLines(dir.resolve("out/observations.tsv")).size());
    }
    @Test void classifyAndFlag() throws Exception {
        Files.writeString(dir.resolve("set_cell_type.tsv"),"source\ttarget\nA\tcanonical type\n");
        assertEquals(0,run(BASE,OBS,"hnoca"),output.toString());
        try(var p=AnalysisFileSupport.open(dir.resolve("out/observations.tsv"),"cell","batch","publication")) {
            var all=p.getRecords();
            assertEquals(1,all.size());
            var r=all.get(0);
            assertEquals("D_1",r.get("cell"));
            assertEquals("canonical type",r.get("cell_type"));
            assertEquals("A",r.get("cell_type_original"));
            assertEquals("D---Done_two---unknown",r.get("batch"));
            assertEquals("Jones, 2022",r.get("publication"));
        }
        assertTrue(output.toString().contains("no match"));
        assertTrue(Files.readString(dir.resolve("out/excluded.tsv")).contains("gm_V337M"));
    }
}
