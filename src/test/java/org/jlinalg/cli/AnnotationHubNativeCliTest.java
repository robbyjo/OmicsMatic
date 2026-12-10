/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.sql.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class AnnotationHubNativeCliTest {
    @TempDir Path tmp;

    private Path sql(String name, String... statements) throws Exception {
        Path path = tmp.resolve(name);
        try (var c = DriverManager.getConnection("jdbc:sqlite:" + path); var st = c.createStatement()) {
            for (String query : statements) st.execute(query);
        }
        return path;
    }

    private Path catalog() throws Exception {
        return sql("catalog.sqlite",
            "CREATE TABLE resources(id INTEGER PRIMARY KEY,ah_id,title,dataprovider,species,taxonomyid,genome,description,coordinate_1_based,maintainer,rdatadateadded,preparerclass,rdatadateremoved)",
            "CREATE TABLE timestamp(timestamp)", "INSERT INTO timestamp VALUES ('2019-10-30 11:30:00')",
            "CREATE TABLE biocversions(resource_id,biocversion)", "CREATE TABLE rdatapaths(resource_id,rdataclass,rdatapath)",
            "CREATE TABLE input_sources(resource_id,sourceurl,sourcetype)", "CREATE TABLE tags(resource_id,tag)",
            "INSERT INTO resources(id,ah_id,title,species,rdatadateadded,rdatadateremoved) VALUES "
                + "(1,'AH20','Ensembl 99 EnsDb','Homo sapiens','2019-09-01',NULL),"
                + "(2,'AH3','human org','Homo sapiens','2020-04-01',NULL),"
                + "(3,'AH2','obsolete org','Homo sapiens','2019-10-01',NULL),"
                + "(4,'AH90','newer','Homo sapiens','2019-09-02',NULL),"
                + "(5,'AH7','removed','Homo sapiens','2019-09-02','2019-10-29')",
            "INSERT INTO biocversions VALUES (1,'3.9'),(2,'3.10'),(3,'3.9'),(4,'3.11'),(5,'3.10')",
            "INSERT INTO rdatapaths VALUES (1,'EnsDb','ens99'),(2,'OrgDb','org'),(3,'OrgDb','old'),(4,'EnsDb','new'),(5,'EnsDb','rem')",
            "INSERT INTO tags VALUES (1,'Human'),(1,'Transcripts'),(1,'Human')",
            "INSERT INTO input_sources VALUES (1,'https://example.org/ens','SQLite')");
    }

    private int run(String op,String... args) {
        return AnnotationHubNativeCli.run(op,args,System.out,System.err);
    }
    private List<String> ids(String folder) throws IOException {
        return Files.readAllLines(tmp.resolve(folder).resolve("resources.tsv")).stream()
                .skip(1).map(s -> s.split("\t")[0]).toList();
    }

    @Test void visibilityUsesNumericVersionCurrentOrgDbAndRemovalBoundary() throws Exception {
        Path db = catalog();
        assertEquals(0,run("query","--catalog",db.toString(),"--out",tmp.resolve("now").toString()));
        assertEquals(List.of("AH20","AH3"),ids("now"));
        assertEquals(0,run("query","--catalog",db.toString(),"--snapshot","2019-10-28","--out",tmp.resolve("before").toString()));
        assertEquals(List.of("AH20","AH3","AH7"),ids("before"));
        assertEquals(2,run("query","--catalog",db.toString(),"--snapshot","2019-10-31","--out",tmp.resolve("late").toString()));
        assertFalse(Files.exists(tmp.resolve("late/resources.tsv")));
    }

    @Test void queryUsesCollapsedMetadataAndExcludesAccessionsFromGrep() throws Exception {
        Path db = catalog(), terms = tmp.resolve("terms.txt");
        Files.writeString(terms,"ensembl (98|99) ensdb\nTRANSCRIPTS\nsqlite\n");
        assertEquals(0,run("query","--catalog",db.toString(),"--patterns",terms.toString(),"--species","Homo sapiens","--out",tmp.resolve("hits").toString()));
        assertEquals(List.of("AH20"),ids("hits"));
        Files.writeString(terms,"^AH20$\n");
        assertEquals(0,run("query","--catalog",db.toString(),"--patterns",terms.toString(),"--out",tmp.resolve("empty").toString()));
        assertEquals(List.of(),ids("empty"));
        assertTrue(Files.readString(tmp.resolve("empty/WARNINGS.md")).contains("No visible"));
        assertEquals(0,run("query","--catalog",db.toString(),"--genome","NA","--out",tmp.resolve("literal").toString()));
        assertEquals(List.of(),ids("literal"));
    }

    private Path ensdb() throws Exception {
        return sql("ens.sqlite","CREATE TABLE metadata(name,value)",
                "INSERT INTO metadata VALUES ('Db type','EnsDb'),('Organism','Homo sapiens'),('taxonomy_id','9606'),('ensembl_version','99')",
                "CREATE TABLE tx(tx_id TEXT, gene_id TEXT, tx_seq_start INTEGER,tx_id_version TEXT)",
                "INSERT INTO tx VALUES ('ENST2','ENSG1',15,'ENST2.4'),('ENST1','ENSG1',5,'ENST1.1'),('ENST3','ENSG2',15,'ENST3.1')");
    }

    @Test void positionalMappingUsesVersionedTranscriptsAndStableStartOrder() throws Exception {
        Path db = ensdb();
        assertEquals(0,run("tx2gene","--ensdb",db.toString(),"--out",tmp.resolve("all").toString()));
        assertEquals(List.of("transcript\tgene","ENST1.1\tENSG1","ENST2.4\tENSG1","ENST3.1\tENSG2"),Files.readAllLines(tmp.resolve("all/tx2gene.tsv")));
        assertEquals("tx_id_version\tgene_id",Files.readAllLines(tmp.resolve("all/author-tx2gene.tsv")).get(0));
        Path ids = tmp.resolve("ids.txt");
        Files.writeString(ids,"ENST3.1\nENST2\nENST1.1\nENST3.1\n");
        assertEquals(0,run("tx2gene","--ensdb",db.toString(),"--ids",ids.toString(),"--out",tmp.resolve("some").toString()));
        assertEquals(List.of("transcript\tgene","ENST1.1\tENSG1","ENST3.1\tENSG2"),Files.readAllLines(tmp.resolve("some/tx2gene.tsv")));
        assertEquals(List.of("row\ttranscript\tgene\tstatus","1\tENST3.1\tENSG2\tmatched","2\tENST2\t\tunmatched",
                "3\tENST1.1\tENSG1\tmatched","4\tENST3.1\tENSG2\tmatched"),Files.readAllLines(tmp.resolve("some/matches.tsv")));
        assertEquals(0,run("tx2gene","--ensdb",db.toString(),"--id-column","tx_id","--out",tmp.resolve("bare").toString()));
        assertTrue(Files.readString(tmp.resolve("bare/tx2gene.tsv")).contains("ENST2\tENSG1"));
    }

    @Test void invalidOrUnrestoredDatabaseCannotYieldPartialMap() throws Exception {
        Path db = ensdb();
        try (var c = DriverManager.getConnection("jdbc:sqlite:" + db); var st = c.createStatement()) {
            st.executeUpdate("INSERT INTO tx VALUES ('ENST1','ENSG2',16,'ENST1.1')");
        }
        assertEquals(2,run("tx2gene","--ensdb",db.toString(),"--out",tmp.resolve("bad").toString()));
        assertFalse(Files.exists(tmp.resolve("bad/author-tx2gene.tsv")));
        assertEquals(3,run("tx2gene","--ensdb",tmp.resolve("missing.sqlite").toString(),"--out",tmp.resolve("absent").toString()));
    }
}
