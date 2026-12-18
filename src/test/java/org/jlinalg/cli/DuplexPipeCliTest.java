/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class DuplexPipeCliTest {
    @TempDir Path dir;
    private Path run(int rc,String name,String... args) throws Exception {
        Path out=dir.resolve(name);
        var command=new ArrayList<>(List.of(args));
        command.addAll(List.of("--out",out.toString()));
        var buffer=new ByteArrayOutputStream();
        var log=new PrintStream(buffer);
        assertEquals(rc,DuplexPipeCli.run(command.toArray(String[]::new),log,log),buffer::toString);
        String status=Files.readString(out.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":"+rc));
        assertTrue(Files.isRegularFile(out.resolve("manifest.yaml")));
        assertFalse(Files.exists(out.resolve("run")));
        String warn=Files.readString(out.resolve("WARNINGS.md"));
        if (rc!=0) {
            String expected=rc==2 ? "FAIL2" : "SKIP3";
            assertTrue(buffer.toString().contains(expected) && warn.contains(expected));
            for (String file:List.of("counts.tsv.gz","pairs.bam","variants.vcf","clipped.bam","summary.tsv"))
                assertFalse(Files.exists(out.resolve(file)));
        }
        return out;
    }

    @Test void literalTalliesMatchP036() throws Exception {
        Path file=dir.resolve("data.mpileup");
        Files.writeString(file,"chr17\t10\tT\t2\t.,+2AC\tII\n");
        Path out=run(0,"counts","counts","--pileup",file.toString());
        try (var in=new GZIPInputStream(Files.newInputStream(out.resolve("counts.tsv.gz")))) {
            assertTrue(new String(in.readAllBytes()).endsWith("\nchr17\t10\tT\t2\t2\t1\t1\t0\t0\t0\t0\t4\n"));
        }
        assertTrue(Files.readString(out.resolve("summary.tsv")).contains("pileup_depth_mismatch_rows\t1\n"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("ALT"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("completed"));
    }

    @Test void noResult() throws Exception {
        Path f=Files.createFile(dir.resolve("empty"));
        Path out=run(0,"out","counts","--pileup",f.toString());
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("NO_RESULT"));
    }

    @Test void unavailableInputs() throws Exception {
        run(3,"missing","pairs","--bam",dir.resolve("missing.bam").toString());
        run(3,"nopile","counts","--pileup",dir.resolve("missing.tsv").toString());
        run(3,"norun","run","--reference",dir.resolve("absent.fa").toString());
    }

    @Test void malformedIsNeverPublished() throws Exception {
        Path p=dir.resolve("bad");
        Files.writeString(p,"chr17\t10\tG\t2\t.,\tII\nmissing\n");
        run(2,"invalid","counts","--pileup",p.toString());
        run(2,"malformed","pairs","--bam",p.toString());
        run(2,"incomplete","counts");
    }

    @Test void refuseCrossModeOptions() {
        var buf=new ByteArrayOutputStream();
        var err=new PrintStream(buf);
        String[] args={"resume","--read1","not-used","--out",dir.resolve("dest").toString()};
        assertEquals(2,DuplexPipeCli.run(args,err,err));
        assertFalse(Files.exists(dir.resolve("dest")));
        assertFalse(DuplexPipeCli.allowed("pairs").contains("bed"));
    }

    @Test void layoutsAndFrozenThresholds() {
        assertEquals("8M1S142T",DuplexPipeRun.structure("8M1S142T"));
        assertEquals("10M1S+T",DuplexPipeRun.structure("10M1S+T"));
        for (String s:List.of("8M1S","8M1S+T extra","0M1S142T","142T","8M-1S142T"))
            assertThrows(IllegalArgumentException.class,()->DuplexPipeRun.structure(s));
        assertFalse(DuplexPipeCli.allowed("run").contains("min-af"));
        assertFalse(DuplexPipeCli.allowed("run").contains("profile"));
    }

    @Test void noOverwrite() throws Exception {
        Path d=Files.createDirectory(dir.resolve("previous"));
        Path file=Files.writeString(d.resolve("counts.tsv.gz"),"keep");
        assertEquals(2,DuplexPipeCli.run(new String[]{"counts","--out",d.toString()},System.out,System.err));
        assertEquals("keep",Files.readString(file));
    }
}
