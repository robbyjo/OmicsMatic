/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMProgramRecord;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PacBioCcsBamTest {
    private static final String MOVIE = "m84000_230101_123456_s1";
    private static final String RG = "b0776b05/0--0";
    private static final String CCS = "7.0.0";
    @TempDir Path dir;

    private static SAMReadGroupRecord group(String id, boolean subreads) {
        var rg = new SAMReadGroupRecord(id);
        rg.setSample("sample");
        rg.setPlatform("PACBIO");
        rg.setPlatformUnit(MOVIE);
        rg.setPlatformModel(subreads ? "SEQUELII" : "REVIO");
        rg.setDescription("READTYPE=" + (subreads ? "SUBREAD" : "CCS") + ";FRAMERATEHZ=100");
        return rg;
    }

    private static SAMFileHeader header(boolean subreads) {
        var h = new SAMFileHeader();
        h.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        h.addReadGroup(group(RG, subreads));
        if (!subreads) {
            var pg = new SAMProgramRecord("ccs.1");
            pg.setProgramName("ccs");
            pg.setProgramVersion("7.0.0 (commit v7.0.0)");
            h.addProgramRecord(pg);
            var lima = new SAMProgramRecord("lima");
            lima.setProgramName("lima");
            lima.setProgramVersion("2.6.0");
            h.addProgramRecord(lima);
        }
        return h;
    }

    private static SAMRecord read(SAMFileHeader h, int hole, String suffix, int length) {
        var r = new SAMRecord(h);
        r.setReadName(MOVIE + "/" + hole + "/" + suffix);
        r.setReadUnmappedFlag(true);
        r.setReadString("A".repeat(length));
        r.setAttribute("zm", hole);
        r.setAttribute("RG", RG);
        return r;
    }

    private static SAMRecord ccs(SAMFileHeader h, int hole, int len, int np, float rq) {
        var r = read(h, hole, "ccs", len);
        r.setBaseQualityString("I".repeat(len));
        r.setAttribute("np", np);
        r.setAttribute("rq", rq);
        return r;
    }

    private static SAMRecord sub(SAMFileHeader h, int hole, int start, int end) {
        var r = read(h, hole, start + "_" + end, end - start);
        r.setAttribute("qs", start);
        r.setAttribute("qe", end);
        r.setMappingQuality(255);
        return r;
    }

    private Path bam(SAMFileHeader h, SAMRecord... records) throws IOException {
        Path bam = Files.createTempFile(dir, "movie-", ".bam");
        try (var out = new SAMFileWriterFactory().setUseAsyncIo(false).setCreateIndex(false)
                .makeBAMWriter(h, true, bam)) {
            for (var r : records) out.addAlignment(r);
        }
        return bam;
    }

    private void invalid(boolean subreads, SAMFileHeader h, SAMRecord... records) throws IOException {
        Path path = bam(h, records);
        assertThrows(IOException.class, () -> PacBioCcsBam.inspect(path, CCS, subreads));
    }

    @Test void revioLimaGroupsMayBeOutOfOrderAndShareOneMovie() throws IOException {
        var h = header(false);
        var extra = group("b0776b05/1--1", false);
        h.addReadGroup(extra);
        var almost = ccs(h, 63, 5, 1, Math.nextDown(0.99f));
        almost.setAttribute("RG", extra.getId());
        Path input = bam(h, ccs(h, Integer.MAX_VALUE, 14, 4, 1f), almost, ccs(h, 32768, 9, 2, 0.99f),
                ccs(h, 0, 3, 7, 0f), ccs(h, 64, 11, 5, .995f));
        assertEquals(new PacBioCcsBam.Stats(MOVIE, "REVIO", CCS, 5, 5, 42, 3, 34, 19, 3, 14, 1, 7),
                PacBioCcsBam.inspect(input, CCS, false));
        assertThrows(IOException.class, () -> PacBioCcsBam.inspect(input, "6.4.0", false));
        assertThrows(IOException.class, () -> PacBioCcsBam.inspect(input, CCS, true));
        invalid(false, h, ccs(h, 4, 4, 1, 1f), almost, ccs(h, 4, 4, 1, 1f));
    }

    @Test void sequelSubreadsCountZmwsAndAllowGapsAndTouchingIntervals() throws IOException {
        var h = header(true);
        Path input = bam(h, sub(h, 10, 2, 7), sub(h, 10, 7, 10),
                sub(h, 10, 20, 26), sub(h, 1, 0, 8));
        assertEquals(new PacBioCcsBam.Stats(MOVIE, "SEQUELII", "-", 4, 2, 22, 0, 0, 0, 3, 8, 0, 0),
                PacBioCcsBam.inspect(input, "6.4.0", true));
        assertThrows(IOException.class, () -> PacBioCcsBam.inspect(input, CCS, false));
        invalid(true, h, sub(h, 1, 0, 5), sub(h, 1, 4, 7));
        invalid(true, h, sub(h, 1, 8, 10), sub(h, 1, 3, 5));
        invalid(true, h, sub(h, 1, 0, 5), sub(h, 2, 0, 3), sub(h, 1, 5, 9));
        var shortRead = sub(h, 1, 0, 5);
        shortRead.setReadString("ACGT");
        invalid(true, h, shortRead);
        for (String key : List.of("qs", "qe", "zm")) {
            var changed = sub(h, 1, 0, 5);
            changed.setAttribute(key, 42);
            invalid(true, h, changed);
        }
    }

    @Test void emptyBamsHaveZeroStatisticsAndVersionComesFromCcs() throws IOException {
        var h = header(false);
        h.getReadGroup(RG).setPlatformModel("SEQUELII");
        h.getProgramRecord("ccs.1").setProgramVersion("6.4.0 (commit v6.4.0-build)");
        assertEquals(new PacBioCcsBam.Stats(MOVIE, "SEQUELII", "6.4.0", 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
                PacBioCcsBam.inspect(bam(h), "6.4.0", false));
        assertEquals(new PacBioCcsBam.Stats(MOVIE, "SEQUELII", "-", 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
                PacBioCcsBam.inspect(bam(header(true)), CCS, true));
        h.getProgramRecord("ccs.1").setProgramVersion("7.0.01");
        invalid(false, h);
        h.setProgramRecords(List.of(h.getProgramRecord("lima")));
        invalid(false, h);
    }

    @Test void rejectsIncompatibleHeadersAndBadReadGroups() throws IOException {
        invalid(false, new SAMFileHeader());
        var h = header(false);
        h.getReadGroup(RG).setPlatform("ILLUMINA");
        invalid(false, h);
        h = header(true);
        h.getReadGroup(RG).setPlatformModel("REVIO");
        invalid(true, h);
        for (String ds : List.of("READTYPE=SUBREAD", "READTYPE=CCS;READTYPE=CCS", "OTHER=CCS")) {
            h = header(false);
            h.getReadGroup(RG).setDescription(ds);
            invalid(false, h);
        }
        h = header(false);
        var extra = group("different", false);
        extra.setPlatformUnit("another_movie");
        h.addReadGroup(extra);
        invalid(false, h);
        h = header(false);
        var r = ccs(h, 1, 9, 2, .99f);
        r.setAttribute("RG", "unknown");
        invalid(false, h, r);
        r.setAttribute("RG", null);
        invalid(false, h, r);
    }

    @Test void rejectsInvalidCcsTagsAndNames() throws IOException {
        var h = header(false);
        for (Object q : Arrays.asList(-.01f, 1.01f, Float.NaN, Float.POSITIVE_INFINITY, 1, ".99", null)) {
            var read = ccs(h, 1, 4, 1, 1f);
            read.setAttribute("rq", q);
            invalid(false, h, read);
        }
        for (Object n : Arrays.asList(0, -1, 1.0f, "1", null)) {
            var read = ccs(h, 1, 4, 1, 1f);
            read.setAttribute("np", n);
            invalid(false, h, read);
        }
        for (String name : List.of("other/1/ccs", MOVIE + "/9/ccs", MOVIE + "/1/ccs/fwd",
                MOVIE + "/1/0_4", MOVIE + "/1", MOVIE + "/2147483648/ccs", MOVIE + "/+1/ccs")) {
            var read = ccs(h, 1, 4, 1, 1f);
            read.setReadName(name);
            invalid(false, h, read);
        }
    }

    @Test void rejectsMappedPlacedAndPairedRecords() throws IOException {
        var h = header(false);
        h.addSequence(new SAMSequenceRecord("chr1", 512));
        var r = ccs(h, 1, 4, 4, .99f);
        r.setReferenceName("chr1");
        r.setAlignmentStart(1);
        invalid(false, h, r);
        r.setReadUnmappedFlag(false);
        r.setCigarString("4M");
        invalid(false, h, r);
        var mate = ccs(h, 2, 5, 3, .99f);
        mate.setFlags(77);
        invalid(false, h, mate);
    }

    @Test void validatesFirstBlockCrcAndFinalEof() throws IOException {
        var h = header(false);
        Path input = bam(h, ccs(h, 2, 6, 3, 1f));
        byte[] bytes = Files.readAllBytes(input);
        Files.write(input, Arrays.copyOf(bytes, bytes.length - 1));
        assertThrows(IOException.class, () -> PacBioCcsBam.inspect(input, CCS, false));
        int blockLength = 1 + (bytes[16] & 255) + ((bytes[17] & 255) << 8);
        bytes[blockLength - 8] ^= 1;
        Files.write(input, bytes);
        assertThrows(IOException.class, () -> PacBioCcsBam.inspect(input, CCS, false));
    }
}
