/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.sql.DriverManager;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BiocFileCacheCliTest {
    @TempDir Path dir;

    private Path cache() throws Exception {
        Path cache = Files.createDirectory(dir.resolve("RNA cache #1"));
        Path external = Files.writeString(dir.resolve("outside.txt"),"original local data");
        Files.writeString(cache.resolve("download_99.sqlite"),"downloaded payload");
        Path db = cache.resolve("BiocFileCache.sqlite");
        try (var con = DriverManager.getConnection("jdbc:sqlite:" + db.toUri().toASCIIString());
             var create = con.createStatement()) {
            create.execute("CREATE TABLE resource (id INTEGER PRIMARY KEY,rid TEXT,rname TEXT,rtype TEXT,fpath TEXT,rpath TEXT)");
            try (var insert = con.prepareStatement("INSERT INTO resource VALUES (?,?,?,?,?,?)")) {
                String[][] records = {
                    {"BFC2","Ensembl 99","web","https://example.org/ensdb","download_99.sqlite"},
                    {"BFC1","Ensembl 99","local",external.toString(),external.toString()},
                    {"BFC3","reserved file","relative",null,"unfilled"}
                };
                for (String[] row : records) {
                    insert.setInt(1,Integer.parseInt(row[0].substring(3)));
                    for (int i = 0; i < row.length; i++) insert.setString(i+2,row[i]);
                    insert.executeUpdate();
                }
            }
        }
        return cache;
    }

    private int run(String op, Path cache, String output, String... flags) throws Exception {
        var args = new ArrayList<>(List.of(op,"--cache",cache.toString(),"--out",dir.resolve(output).toString()));
        args.addAll(List.of(flags));
        try (var sink = new PrintStream(OutputStream.nullOutputStream())) {
            return BiocFileCacheCli.run(args.toArray(String[]::new),sink,sink);
        }
    }

    private List<String[]> rows(String output) throws Exception {
        return Files.readAllLines(dir.resolve(output+"/resources.tsv")).stream()
                .skip(1).map(s -> s.split("\t",-1)).toList();
    }

    @Test void listsDuplicateNamesAndTypesWithTheirSourcePaths() throws Exception {
        Path cache = cache();
        Path db = cache.resolve("BiocFileCache.sqlite");
        byte[] before = Files.readAllBytes(db);
        assertEquals(0,run("list",cache,"all"));
        var found = rows("all");
        assertEquals(List.of("BFC1","BFC2","BFC3"),found.stream().map(r -> r[0]).toList());
        assertEquals(dir.resolve("outside.txt").toString(),found.get(0)[4]);
        assertEquals("https://example.org/ensdb",found.get(1)[3]);
        assertEquals(cache.resolve("download_99.sqlite"),Path.of(found.get(1)[4]));
        assertEquals(List.of("true","true","false"),found.stream().map(r -> r[5]).toList());
        assertTrue(Files.readString(dir.resolve("all/WARNINGS.md")).contains("restore the payload"));
        assertArrayEquals(before,Files.readAllBytes(db));
        assertEquals(0,run("list",cache,"names","--name","Ensembl 99"));
        assertEquals(2,rows("names").size());
        assertEquals(0,run("list",cache,"case","--name","ensembl 99"));
        assertTrue(rows("case").isEmpty());
    }

    @Test void resolvesExactIdsInResourceOrderAndKeepsMissingPathsVisible() throws Exception {
        Path cache = cache();
        Path ids = Files.writeString(dir.resolve("ids.txt"),"BFC3\nBFC1\nBFC3\n");
        assertEquals(0,run("resolve",cache,"group","--rids",ids.toString()));
        assertEquals(List.of("BFC1","BFC3"),rows("group").stream().map(r -> r[0]).toList());
        assertEquals(0,run("resolve",cache,"single","--rid","BFC2"));
        assertEquals("BFC2",rows("single").get(0)[0]);
    }

    @Test void unknownIdsAndMalformedSchemasFailWithoutPartialResults() throws Exception {
        Path cache = cache();
        Path mixed = Files.writeString(dir.resolve("ids.txt"),"BFC1\nBFC9999\n");
        assertEquals(2,run("resolve",cache,"unknown","--rids",mixed.toString()));
        assertFalse(Files.exists(dir.resolve("unknown/resources.tsv")));
        assertTrue(Files.readString(dir.resolve("unknown/WARNINGS.md")).contains("BFC9999"));
        assertEquals(2,run("resolve",cache,"conflict","--rids",mixed.toString(),"--rid","BFC1"));
        Path malformed=Files.createDirectory(dir.resolve("bad"));
        Files.writeString(malformed.resolve("BiocFileCache.sqlite"),"broken cache");
        assertEquals(2,run("list",malformed,"corrupt"));
        assertFalse(Files.exists(dir.resolve("corrupt/resources.tsv")));
    }

    @Test void missingCacheSkipsWithRestoreAction() throws Exception {
        assertEquals(3,run("list",dir.resolve("absent"),"skip"));
        assertFalse(Files.exists(dir.resolve("absent")));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("Supply an existing BiocFileCache directory"));
    }
}
