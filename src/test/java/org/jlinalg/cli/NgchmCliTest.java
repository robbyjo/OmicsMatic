/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class NgchmCliTest {
    @TempDir Path dir;
    int run(String... args) {
        var stream=new PrintStream(new ByteArrayOutputStream());
        return NgchmCli.run(args,stream,stream);
    }
    @Test void help(){ assertEquals(0,run("--help")); }
    @Test void badCommand(){ assertEquals(2,run("cnv")); }
    @Test void typo(){ assertEquals(2,run("infercnv","--group","x")); }
    @Test void missingInput(){ assertEquals(3,run("infercnv","--object",dir.resolve("missing").toString(),
            "--out",dir.resolve("run").toString())); }
    @Test void defaults() throws IOException {
        assertEquals(List.of("NGCHM","1.0"),NgchmCli.parameters(Map.of()));
    }
    @Test void explicitScale() throws IOException {
        assertEquals(List.of("CNV15","0.0","-0.5","0.5"),NgchmCli.parameters(
                Map.of("title","CNV15","low","-0.5","high","0.5","center","0")));
    }
    @Test void invalidLimit(){
        for(String v:List.of("1","2","NaN","-Infinity"))
            assertThrows(IOException.class,()->NgchmCli.parameters(Map.of("low",v,"high","3")));
    }
    @Test void unpairedLimits(){
        for(String key:List.of("low","high"))
            assertThrows(IOException.class,()->NgchmCli.parameters(Map.of(key,"2")));
    }
    @Test void invalidTitle(){
        for(String s:List.of("",".","../CNV","A B","file/path","A+B"))
            assertThrows(IOException.class,()->NgchmCli.parameters(Map.of("title",s)));
    }
    void archive(int bytes,String... entries) throws IOException {
        Path file=dir.resolve("map.ngchm");
        try (var z=new ZipOutputStream(Files.newOutputStream(file))) {
            for(String p:entries) {
                z.putNextEntry(new ZipEntry(p));
                z.write(new byte[p.endsWith(".tile")?bytes:2]);
                z.closeEntry();
            }
        }
        NgchmCli.checkArchive(file,"X");
    }
    @Test void tileAlignment() throws IOException {
        archive(8,"X/mapData.json","X/mapConfig.json","X/dl1/tn/tn.1.1.tile");
    }
    @Test void emptyTile(){ assertThrows(IOException.class,()->archive(0,"X/mapData.json","X/mapConfig.json","X/map.tile")); }
    @Test void truncatedTile(){ assertThrows(IOException.class,()->archive(7,"X/mapData.json","X/mapConfig.json","X/map.tile")); }
    @Test void noTile(){ assertThrows(IOException.class,()->archive(4,"X/mapData.json","X/mapConfig.json")); }
    @Test void noLabels(){ assertThrows(IOException.class,()->archive(4,"X/mapConfig.json","X/map.tile")); }
    @Test void wrongMap(){ assertThrows(IOException.class,()->archive(4,"X/mapData.json","X/mapConfig.json","Y/map.tile")); }
}
