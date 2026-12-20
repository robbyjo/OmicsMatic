/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class PacBioCcsCliTest {
    @TempDir Path tmp;
    private final ByteArrayOutputStream messages=new ByteArrayOutputStream();
    private final PrintStream log=new PrintStream(messages);

    private Path run(int code,String name,String... args) throws IOException {
        Path output=tmp.resolve(name);
        var opts=new ArrayList<>(List.of("ccs"));
        opts.addAll(List.of(args));
        opts.addAll(List.of("--out",output.toString(),"--no-log","--no-config"));
        assertEquals(code,JLinAlgCli.run(opts.toArray(String[]::new),log,log),messages::toString);
        String status=Files.readString(output.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":"+code));
        assertFalse(Files.exists(output.resolve("work")));
        if (code!=0) {
            String marker=code==3?"SKIP3":"FAIL2";
            assertTrue(messages.toString().contains(marker));
            assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(marker));
            assertFalse(Files.exists(output.resolve("summary.tsv")));
            assertFalse(Files.exists(output.resolve("reads.ccs.bam")));
        }
        return output;
    }

    private String fixture(float accuracy,boolean subreads) {
        return fixture(accuracy,subreads,5,"7.0.0");
    }

    private String fixture(float accuracy,boolean subreads,int hole,String version) {
        var file=tmp.resolve("test input.bam");
        var header=new SAMFileHeader();
        var rg=new SAMReadGroupRecord("a");
        rg.setSample("control");
        rg.setPlatform("PACBIO");
        rg.setPlatformUnit("movie");
        rg.setPlatformModel(subreads || version.equals("6.4.0")?"SEQUELII":"REVIO");
        rg.setDescription("READTYPE="+(subreads?"SUBREAD":"CCS"));
        header.addReadGroup(rg);
        if (!subreads) {
            SAMProgramRecord ccs=header.createProgramRecord();
            ccs.setProgramName("ccs");
            ccs.setProgramVersion(version+" (commit v"+version+")");
        }
        try (var w=new SAMFileWriterFactory().makeBAMWriter(header,true,file.toFile())) {
            var r=new SAMRecord(header);
            r.setReadUnmappedFlag(true);
            r.setReadName("movie/"+hole+(subreads?"/0_6":"/ccs"));
            r.setReadString("ACTGAC");
            r.setBaseQualityString("IIIIII");
            r.setAttribute("RG","a");
            r.setAttribute("zm",hole);
            r.setAttribute("rq",accuracy);
            if (subreads) {
                r.setAttribute("qs",0);
                r.setAttribute("qe",6);
            } else r.setAttribute("np",9);
            w.addAlignment(r);
        }
        return file.toString();
    }

    @Test void sameMovieAndCountDoNotProveMoleculeIdentity() throws IOException {
        var source=PacBioCcsBam.subreads(Path.of(fixture(1,true)));
        var match=Path.of(fixture(1,false,5,"6.4.0"));
        assertEquals(1,source.inspectProduct(match).molecules());
        for (int hole : new int[]{7,69,32773}) {
            var other=Path.of(fixture(1,false,hole,"6.4.0"));
            var fail=assertThrows(IOException.class,()->source.inspectProduct(other));
            assertTrue(fail.getMessage().contains("absent"));
        }
    }

    @Test void revio() throws IOException {
        String path=fixture(.99f,false);
        Path result=run(0,"revio","audit","--edition","7.0.0","--input",path);
        assertEquals("movie\tREVIO\t7.0.0\t1\t1\t6\t1\t6\t9\t6\t6\t9\t9",Files.readAllLines(result.resolve("summary.tsv")).get(1));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("instrument"));
        assertTrue(Files.readString(result.resolve("manifest.yaml")).contains(FollowupSupport.hash(Path.of(path))));
        assertTrue(Files.readString(result.resolve("analysis-status.json")).contains("completed"));
    }
    @Test void noHifi() throws IOException {
        Path output=run(0,"low","audit","--input",fixture(.98f,false),"--edition","7.0.0");
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("no_result"));
        assertTrue(messages.toString().contains("NO_RESULT"));
    }
    @Test void changedEdition() throws IOException {
        run(2,"bad","audit","--input",fixture(1,false),"--edition","6.4.0");
    }
    @Test void noDowngrade() throws IOException {
        run(3,"skip","generate","--edition","7.0.0","--input",fixture(1,true));
        assertTrue(messages.toString().contains("instrument"));
    }
    @Test void missingExe() throws IOException {
        run(3,"skip","generate","--edition","6.4.0","--input",fixture(.8f,true));
        assertTrue(messages.toString().contains("--executable"));
    }
    @Test void noInput() throws IOException {
        run(3,"absent","audit","--edition","7.0.0","--input",tmp.resolve("missing").toString());
    }
    @Test void invalidEdition() throws IOException {
        run(2,"wrong","audit","--edition","7.1.0");
    }
    @Test void help() {
        assertEquals(0,PacBioCcsCli.run(new String[]{"--help"},log,log));
        for (String term : List.of("6.4.0","7.0.0","instrument","SKIP3","FAIL2","NO_RESULT"))
            assertTrue(messages.toString().contains(term));
        assertEquals(2,PacBioCcsCli.run(new String[]{"align"},log,log));
    }
}
