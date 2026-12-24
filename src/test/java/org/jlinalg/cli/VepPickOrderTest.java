/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.VepPickOrder;
import org.jlinalg.genetics.VepPickOrder.Candidate;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class VepPickOrderTest {
    @TempDir Path dir;

    @Test void releasesDoNotShareAllTermsOrRanks() {
        var old = new VepPickOrder(87,null);
        var mid = new VepPickOrder(101,null);
        var late = new VepPickOrder(109,null);
        var recent = new VepPickOrder(111,null);
        assertThrows(IllegalArgumentException.class,() -> old.rank("start_retained_variant"));
        assertEquals(15,mid.rank("start_retained_variant"));
        assertThrows(IllegalArgumentException.class,() -> mid.rank("splice_donor_region_variant"));
        assertEquals(14,late.rank("splice_donor_region_variant"));
        assertEquals(12,late.rank("protein_altering_variant"));
        assertEquals(12,late.rank("missense_variant"));
        assertEquals(14,recent.rank("protein_altering_variant"));
        assertEquals(13,recent.rank("missense_variant"));
        assertEquals(2,recent.rank("splice_donor_variant&splice_acceptor_variant"));
        assertThrows(IllegalArgumentException.class,() -> late.rank("coding_transcript_variant"));
        assertThrows(IllegalArgumentException.class,() -> new VepPickOrder(110,null));
        assertThrows(IllegalArgumentException.class,() -> new VepPickOrder(105,"rank,rank"));
    }

    private static Candidate candidate(String canonical, int length, String source) {
        return new Candidate(Map.of("Feature_type","Transcript","CANONICAL",canonical),length,source);
    }

    @Test void eliminatedTranscriptsDoNotNeedLengthEvidence() {
        var p = new VepPickOrder(105,"canonical,length,ensembl");
        var picks = p.select(List.of(candidate("",0,""),candidate("YES",67,"RefSeq"),
                candidate("YES",68,"RefSeq"),candidate("YES",68,"Ensembl")));
        assertEquals(List.of("canonical","length","ensembl","ensembl"),
                picks.stream().map(VepPickOrder.Decision::criterion).toList());
        assertTrue(picks.get(3).selected());
        assertThrows(VepPickOrder.MissingEvidence.class,
                () -> p.select(List.of(candidate("",0,""),candidate("",20,""))));
    }

    private static final String SCHEMA = "Allele|Consequence|Gene|Feature_type|Feature|BIOTYPE|ALLELE_NUM|Existing_variation";
    private static final String PREFIX = "C|missense_variant|G|Transcript|T|protein_coding|1|";
    private static final String ROW = "1\t25\t.\tA\tC\t.\tPASS\tCSQ=";
    private Path invoke(int status,String header,String data,String... more) throws IOException {
        Path input = Files.createTempFile(dir,"input",".vcf");
        Files.writeString(input,"##fileformat=VCFv4.2\n##VEP=\"v105.3\" assembly=\"GRCh38\"\n"
                +"##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: "+header+"\">\n"
                +"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"+data+"\n");
        Path result = dir.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("--select","pick","--release","105","--input",input.toString(),
                "--out",result.toString()));
        args.addAll(List.of(more));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(status,VepToolsCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        if (status!=0) {
            assertTrue(log.toString().contains(status==3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(result.resolve("audit.tsv")));
            assertFalse(Files.exists(result.resolve("selected.tsv")));
        }
        return result;
    }

    @Test void lookupDoesNotInventAnRsidOrSilentlyChooseOne() throws IOException {
        var out = invoke(0,SCHEMA,ROW+PREFIX+"COSV1&rs8&rs8\n"+ROW+PREFIX+"rs7&rs8\n"+ROW+PREFIX);
        var rows = Files.readAllLines(out.resolve("selected.tsv"));
        assertTrue(rows.get(1).contains("\trs8\tRSID\t"));
        assertTrue(rows.get(2).contains("\t\tAMBIGUOUS\t"));
        assertTrue(rows.get(3).contains("\t1:25:A:C\tCOORDINATES\t"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("UNRESOLVED IDs"));
        var missing = invoke(0,SCHEMA.replace("|Existing_variation",""),ROW+PREFIX.substring(0,PREFIX.length()-1));
        assertTrue(Files.readString(missing.resolve("selected.tsv")).contains("\tNO_LOOKUP\t"));
    }

    @Test void missingEvidenceAtLaterRowSuppressesTheEntireSelection() throws IOException {
        var records = ROW+PREFIX+"\n"+ROW+PREFIX+","+PREFIX.replace("|T|","|T2|");
        var length = invoke(3,SCHEMA,records,"--pick-order","length");
        assertTrue(Files.readString(length.resolve("WARNINGS.md")).contains("PICK_LENGTH"));
        invoke(3,SCHEMA,records);
        invoke(2,SCHEMA,records,"--pick-order","canonical,rank","--coding-only","maybe");
        invoke(2,SCHEMA,records.replace("missense_variant","invented"),"--pick-order","rank");
        invoke(0,SCHEMA,records,"--pick-order","ensembl","--cache-source","ensembl");
    }

    @Test void codingRestrictionIsExplicitAndKeepsExcludedEvidence() throws IOException {
        String noncoding = PREFIX.replace("protein_coding","lncRNA").replace("|T|","|N|");
        var out = invoke(0,SCHEMA,ROW+noncoding+","+PREFIX,"--pick-order","rank","--coding-only","yes");
        assertTrue(Files.readString(out.resolve("audit.tsv")).contains("CODING_FILTER"));
        assertTrue(Files.readString(out.resolve("selected.tsv")).contains("\tT\tprotein_coding\t"));
        assertEquals(2,Files.readAllLines(out.resolve("selected.tsv")).size());
    }
}
