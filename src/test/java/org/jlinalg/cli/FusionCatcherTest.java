/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

/** Synthetic reports for the FusionCatcher 0.99.7c evidence and final-table stages. */
class FusionCatcherTest {
    @TempDir Path dir;

    private static final String FINAL="final-list_candidate-fusion-genes.txt";
    private static final String SUMMARY="summary_candidate_fusions.txt";
    private static final String MERGED=String.join("\t",
            "Gene_1_symbol(5end_fusion_partner)","Gene_2_symbol(3end_fusion_partner)",
            "Fusion_description","Counts_of_common_mapping_reads","Spanning_pairs","Spanning_unique_reads",
            "Longest_anchor_found","Fusion_finding_method","Fusion_point_for_gene_1(5end_fusion_partner)",
            "Fusion_point_for_gene_2(3end_fusion_partner)","Gene_1_id(5end_fusion_partner)",
            "Gene_2_id(3end_fusion_partner)","Exon_1_id(5end_fusion_partner)",
            "Exon_2_id(3end_fusion_partner)","Fusion_sequence");
    private static final String HEADER=MERGED+"\tPredicted_effect";
    private static final String PAIRS="first_row\tfirst\tsecond\trows\ttranscripts\treciprocal\tknown\tquestionable\treadthrough";
    private static final List<String> FIELDS=List.of("a","b","label","common","pairs","reads","anchor",
            "method","pointA","pointB","idA","idB","exonA","exonB","sequence");

    private static String evidence(String... changes) {
        String[] row={"A","B","","0","8","4","35","BOWTIE","1:100:+","2:200:-","ID1","ID2","","","."};
        for (int i=0;i<changes.length;i+=2) row[FIELDS.indexOf(changes[i])]=changes[i+1];
        return String.join("\t",row);
    }

    private static String event(String... changes) { return evidence(changes)+"\t."; }

    private static String table(String header,String... data) {
        return header+"\n"+(data.length==0?"":String.join("\n",data)+"\n");
    }

    private String file(String name,String text) throws IOException {
        return Files.writeString(dir.resolve(name),text).toString();
    }

    private Path run(int code,String... options) throws IOException {
        var target=Files.createTempDirectory(dir,"run").resolve("result");
        var args=new ArrayList<>(List.of(options));
        args.addAll(List.of("--out",target.toString()));
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log,true,StandardCharsets.UTF_8)) {
            assertEquals(code,FusionCatcherCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        var status=Files.readString(target.resolve("analysis-status.json")).replaceAll("\\s+","");
        var warnings=Files.readString(target.resolve("WARNINGS.md"));
        assertTrue(status.contains("\"exit_code\":"+code),status);
        assertFalse(warnings.isBlank());
        if (code!=0) {
            String marker=code==3?"SKIP3":"FAIL2";
            assertTrue(warnings.contains(marker),warnings);
            assertTrue(log.toString().contains(marker),log::toString);
            for (String name:List.of("merged.tsv",FINAL,SUMMARY,"pairs.tsv"))
                assertFalse(Files.exists(target.resolve(name)),name);
        } else {
            assertTrue(status.contains("\"status\":\"completed\"") || status.contains("\"status\":\"NO_RESULT\""),status);
        }
        return target;
    }

    private Path report(String op,String... rows) throws IOException {
        return run(0,op,"--input",file("events.tsv",table(op.equals("squish")?MERGED:HEADER,rows)));
    }

    private void filterKeeps(List<String> expected,String... input) throws IOException {
        var out=report("filter",input);
        assertEquals(table(HEADER,expected.toArray(String[]::new)),Files.readString(out.resolve(FINAL)));
    }

    @Test void bothDistancesIncludeTwentyBasesAndRejectedRowsCannotSuppress() throws IOException {
        String a=event(),b=event("pointA","1:120:+","pointB","2:180:-","pairs","7"),
                c=event("pointA","1:121:+","pointB","2:179:-","pairs","6");
        filterKeeps(List.of(a,c),a,b,c);
    }

    @ParameterizedTest
    @ValueSource(strings={"pointA=1:121:+","pointB=2:179:-","pointA=1:100:-","pointB=2:200:+",
            "pointA=3:100:+","pointB=3:200:-","idA=X","idB=Y","reads=5","pairs=9"})
    void earlierCallMustMatchAndDominateOnBothSides(String change) throws IOException {
        var other=event(change.split("=",2));
        filterKeeps(List.of(event(),other),event(),other);
    }

    @Test void filteringNeverReordersOrRetroactivelyRemovesAnEarlierCall() throws IOException {
        var weak=event("pairs","1","reads","1");
        filterKeeps(List.of(weak,event()),weak,event(),weak);
        filterKeeps(List.of(event()),event(),weak);
    }

    @Test void exemptionIsCaseSensitiveAndOnlyAppliesToTheIncomingEvent() throws IOException {
        var exempt=event("label","known,exon-exon");
        filterKeeps(List.of(event(),exempt,exempt),event(),exempt,exempt,event("label","EXON-EXON"));
        filterKeeps(List.of(exempt),exempt,event());
    }

    @Test void sourceUsesConcatenatedIdsAndIgnoresChangesToSymbols() throws IOException {
        var first=event("idA","XY","idB","Z");
        var out=report("filter",first,event("a","Q","idA","X","idB","YZ"));
        assertEquals(table(HEADER,first),Files.readString(out.resolve(FINAL)));
        assertFalse(Files.readString(out.resolve(SUMMARY)).contains("Q--B"));
    }

    @Test void summaryUsesOnlySurvivingEvidenceUnlessExplicitlySummarizingUnfilteredRows() throws IOException {
        var second=event("label","known","pointA","1:101:+");
        var filtered=report("filter",event(),second);
        assertEquals(List.of(PAIRS,"1\tA\tB\t1\t1\tfalse\tfalse\tfalse\tfalse"),
                Files.readAllLines(filtered.resolve("pairs.tsv")));
        var original=report("summarize",event(),second);
        assertEquals(List.of(PAIRS,"1\tA\tB\t2\t2\tfalse\ttrue\tfalse\tfalse"),
                Files.readAllLines(original.resolve("pairs.tsv")));
    }

    @Test void summaryKeepsFirstOrientationAndUnionsLabelsAcrossBothDirections() throws IOException {
        var out=report("summarize",event("a","b","b","A"),event("a","C","b","C"),
                event("a","B","b","a","label","TCGA","idB","OTHER"),
                event("label","conjoing,ReadThrough"),event("pointB","2:250:-"));
        assertEquals(List.of(PAIRS,"1\tB\tA\t4\t3\ttrue\ttrue\ttrue\ttrue",
                "2\tC\tC\t1\t1\ttrue\tfalse\tfalse\tfalse"),Files.readAllLines(out.resolve("pairs.tsv")));
        var text=Files.readString(out.resolve(SUMMARY));
        assertTrue(text.contains("Found 2 fusion gene(s)"));
        assertTrue(text.contains("  * B--A  (reciprocal fusion; already known fusion; probably false positive; readthrough)\n"
                +"  * C--C  (reciprocal fusion)\n"));
        assertTrue(text.contains("Found 4 fusion transcript(s)."));
    }

    @Test void substringMatchesAndHistoricalLabelSpellingsArePreserved() throws IOException {
        var out=report("summarize",event("label","unknown,conjoining"),
                event("a","C","label","pancreases,1000GENOMES"),event("a","D","label","paralogs"));
        assertEquals(List.of(PAIRS,"1\tA\tB\t1\t1\tfalse\ttrue\tfalse\tfalse",
                "2\tC\tB\t1\t1\tfalse\ttrue\ttrue\tfalse","3\tD\tB\t1\t1\tfalse\tfalse\ttrue\tfalse"),
                Files.readAllLines(out.resolve("pairs.tsv")));
    }

    @Test void recognizesEveryReleasedMarkerWithoutDoubleCounting() throws IOException {
        String[] known={"known","tcga","cosmic","cell_lines","prostates","pancreases","chimerdb"};
        String[] questionable={"healthy","conjoing","hpa","banned","paralogs","1000genomes"};
        List<String> input=new ArrayList<>();
        for (int i=0;i<known.length;i++) input.add(event("a","K"+i,"label",known[i]));
        for (int i=0;i<questionable.length;i++) input.add(event("a","Q"+i,"label",questionable[i]));
        var out=report("summarize",input.toArray(String[]::new));
        var rows=Files.readAllLines(out.resolve("pairs.tsv"));
        assertEquals(input.size()+1,rows.size());
        for (int i=0;i<input.size();i++)
            assertTrue(rows.get(i+1).endsWith(i<known.length?"\ttrue\tfalse\tfalse":"\tfalse\ttrue\tfalse"));
    }

    @Test void gzipInputAndHeaderOnlyDataAreHandled() throws IOException {
        Path source=dir.resolve("table.tsv.gz");
        try (var gzip=new GZIPOutputStream(Files.newOutputStream(source))) {
            gzip.write(table(HEADER).getBytes(StandardCharsets.UTF_8));
        }
        var out=run(0,"filter","--input",source.toString());
        assertEquals(table(HEADER),Files.readString(out.resolve(FINAL)));
        assertEquals(List.of(PAIRS),Files.readAllLines(out.resolve("pairs.tsv")));
        assertTrue(Files.readString(out.resolve(SUMMARY)).contains("No fusion genes found.\n\nNo fusion transcripts found."));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("NO_RESULT"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    private List<String> squish(String... rows) throws IOException {
        return Files.readAllLines(report("squish",rows).resolve("merged.tsv"));
    }

    @Test void squishSortsBeforeChoosingRepresentativeAndBorrowsLastAvailableExons() throws IOException {
        var lead=evidence("method","Z","label","known");
        var later=evidence("a","Q","method","Y","pairs","1","exonA","LAST1","exonB","LAST2");
        var middle=evidence("method","Y","pairs","5","exonA","FIRST1","exonB","FIRST2");
        assertEquals(List.of(MERGED,evidence("method","Y;Z","label","known","exonA","LAST1","exonB","LAST2")),
                squish(later,middle,lead));
        var existing=evidence("method","Z","exonA","OWN1","exonB","OWN2");
        assertEquals(List.of(MERGED,evidence("method","Y;Z","exonA","OWN1","exonB","OWN2")),
                squish(middle,existing));
    }

    @Test void squishRequiresMatchingOrderedIdsAndExactPositionsAndHasStableTies() throws IOException {
        var shifted=evidence("pointB","2:201:-");
        var reverse=evidence("idA","ID2","idB","ID1");
        var different=evidence("pointA","1:101:+");
        assertEquals(List.of(MERGED,shifted,reverse,different,evidence()),
                squish(shifted,reverse,different,evidence(),evidence()));
    }

    @Test void sortUsesNumericPairsSymbolsReadsAnchorAndMethodInThatOrder() throws IOException {
        String p=evidence("pairs","10","a","Z","idA","P"),
                a=evidence("a","A","idA","A","reads","10"),
                b=evidence("idA","B","anchor","110"),
                c=evidence("idA","C","method","A"),
                d=evidence("idA","D","method","Z"),
                e=evidence("b","C","idA","E","reads","20"),
                f=evidence("a","B","b","A","idA","F");
        assertEquals(List.of(MERGED,p,a,b,c,d,e,f),squish(f,e,d,c,b,a,p));
    }

    @Test void locusAndDistanceFormattingPreservesSourceCornerCases() throws IOException {
        String[] labels={"dist200kbp","dist200kbp,dist100kbp","dist10kbp,dist100kbp,dist200kbp",
                "dist10kbp,dist100kbp,dist200kbp,dist1000bp","dist1bp"};
        String[] gaps={"100K<gap<200K","10K<gap<100K","1K<gap<10K","gap<1K",""};
        for (int i=0;i<labels.length;i++) {
            var input=evidence("a","igA_LoCuS","b","igB_LOCUS","label","known,short_distance,"+labels[i]);
            assertEquals(List.of(MERGED,evidence("a","IGA@","b","IGB@","label","known,"+gaps[i])),squish(input));
        }
        var noDistance=evidence("label","known,short_distance");
        assertEquals(List.of(MERGED,noDistance),squish(noDistance));
    }

    private static String bowtie(String row) {
        var r=row.split("\t",-1);
        return String.join("\t",r[0],r[1],r[10],r[11],r[12],r[13],r[8],r[9],r[4],r[5],r[6],r[7],r[14]);
    }

    private static final String CANDIDATES=String.join("\t","Fusion_gene_1","Fusion_gene_2","Count_paired-end_reads",
            "Fusion_gene_symbol_1","Fusion_gene_symbol_2","Information_fusion_genes","Analysis_status");
    private static final String PAIR="ID2\tID1\t2\tB\tA\tlabel\tfurther_analysis";
    // The optional evidence routes look up columns by name, regardless of order and case.
    private static final String ROUTE=String.join("\t","COUNTS","Longest_anchor","gene-5end","gene-5end_symbol",
            "chromosome_gene-5end","strand_gene-5end","end_chromosome_part-1-read-mapped-gene-5end",
            "gene-3end","gene-3end_symbol","chromosome_gene-3end","strand_gene-3end",
            "start_chromosome_part-2-of-read-mapped-gene-3end","fusion_sequence");

    private static String supplementary(int reads,int anchor,int point) {
        return reads+"\t"+anchor+"\tID1\tA\t1\t1\t"+point+"\tID2\tB\t2\t-1\t200\t.";
    }

    private Path merge(int code,String standard,String candidates,String... options) throws IOException {
        var args=new ArrayList<>(List.of("merge","--bowtie",file("primary.tsv",standard),
                "--candidates",file("candidates.tsv",candidates)));
        args.addAll(List.of(options));
        return run(code,args.toArray(String[]::new));
    }

    @Test void mergeUsesLastQualifyingPairAndAmbiguousCountWithoutChangingBowtieSupport() throws IOException {
        String candidates=table(CANDIDATES,PAIR,"ID1\tID2\t10\tA\tB\tlatest\tFURTHER_ANALYSIS",
                "ID2\tID1\t15\tB\tA\tignored\tskipped");
        String ambiguous=file("common.tsv","ID1\tID2\t1\nID2\tID1\t5\n");
        var out=merge(0,table(bowtie(MERGED),bowtie(evidence())),candidates,"--ambiguous",ambiguous);
        assertEquals(List.of(MERGED,evidence("common","5","label","latest")),
                Files.readAllLines(out.resolve("merged.tsv")));
    }

    @Test void supplementarySupportUsesReadOrAnchorThenIndependentPairCutoff() throws IOException {
        var extra=file("route.tsv",table(ROUTE,supplementary(1,39,100),supplementary(1,40,110),
                supplementary(2,10,120),supplementary(5,80,130).replace("ID1","ID3")));
        String candidates=table(CANDIDATES,PAIR,"ID3\tID2\t1\tA\tB\tignored\tfurther_analysis");
        var out=merge(0,table(bowtie(MERGED)),candidates,"--star",extra);
        String byReads=evidence("label","label","method","BOWTIE+STAR","pointA","1:120:+","pairs","2","reads","2","anchor","10");
        String byAnchor=evidence("label","label","method","BOWTIE+STAR","pointA","1:110:+","pairs","2","reads","1","anchor","40");
        assertEquals(List.of(MERGED,byReads,byAnchor),Files.readAllLines(out.resolve("merged.tsv")));
    }

    @Test void thresholdOverridesAreRouteSpecificAndZeroAnchorLetsWeakSupportPass() throws IOException {
        String extra=file("route.tsv",table(ROUTE,supplementary(1,12,100)));
        var out=merge(0,table(bowtie(MERGED)),table(CANDIDATES,PAIR),"--star",extra,"--blat",extra,
                "--supporting-pairs-star","3","--supporting-reads-star","3","--anchor2","0");
        assertEquals(List.of(MERGED,evidence("label","label","method","BOWTIE+BLAT","pairs","2",
                "reads","1","anchor","12")),Files.readAllLines(out.resolve("merged.tsv")));
    }

    @Test void defaultMergeCollapsesMethodsButLongReportKeepsEvidenceRows() throws IOException {
        var standard=table(bowtie(MERGED),bowtie(evidence()));
        String extra=file("route.tsv",table(ROUTE,supplementary(5,50,100)));
        String candidates=table(CANDIDATES,PAIR);
        var concise=merge(0,standard,candidates,"--star",extra);
        assertEquals(List.of(MERGED,evidence("label","label","method","BOWTIE;BOWTIE+STAR")),
                Files.readAllLines(concise.resolve("merged.tsv")));
        var full=merge(0,standard,candidates,"--star",extra,"--long-report");
        assertEquals(List.of(MERGED,evidence("label","label"),evidence("label","label","method","BOWTIE+STAR",
                "pairs","2","reads","5","anchor","50")),Files.readAllLines(full.resolve("merged.tsv")));
    }

    @ParameterizedTest @ValueSource(strings={"star","blat","bwa","bowtie2","spotlight"})
    void supplementaryMethodsRetainTheirSourceNames(String name) throws IOException {
        var extra=file("route.tsv",table(ROUTE,supplementary(4,35,100)));
        var out=merge(0,table(bowtie(MERGED)),table(CANDIDATES,PAIR),"--"+name,extra);
        var method="BOWTIE+"+name.toUpperCase(Locale.ROOT);
        assertEquals(List.of(MERGED,evidence("label","label","method",method,"pairs","2")),
                Files.readAllLines(out.resolve("merged.tsv")));
    }

    @Test void missingEvidenceFilesSkipWithNoPartialResults() throws IOException {
        String absent=dir.resolve("absent.tsv").toString();
        run(3,"summarize","--input",absent);
        merge(3,table(bowtie(MERGED),bowtie(evidence())),table(CANDIDATES,PAIR),"--star",absent);
    }

    @Test void malformedOrOrphanedEvidenceFailsWithoutPublishingAnIncompleteMerge() throws IOException {
        merge(2,table(bowtie(MERGED),bowtie(evidence())),table(CANDIDATES,PAIR.replace("further_analysis","skipped")));
        merge(2,table(bowtie(MERGED)),table(CANDIDATES,PAIR),"--star",file("bad.tsv",table("counts","2")));
        merge(2,table(bowtie(MERGED),bowtie(evidence("pairs","bad"))),table(CANDIDATES,PAIR));
    }

    @ParameterizedTest
    @ValueSource(strings={"pointA=bad","pointB=2:not-a-number:+","pairs=-1","reads=1.5","reads=NaN"})
    void invalidSecondRowFailsBeforeAnyReportIsPublished(String change) throws IOException {
        var invalid=event(change.split("=",2));
        run(2,"filter","--input",file("bad.tsv",table(HEADER,event(),invalid)));
    }

    @Test void requireCorrectHeaderAndWidthForTheSelectedStage() throws IOException {
        run(2,"summarize","--input",file("short.tsv",table(MERGED,evidence())));
        run(2,"filter","--input",file("wrong.tsv",table(HEADER.replace("Spanning_pairs","Wrong"),event())));
        run(2,"filter","--input",file("shortRow.tsv",table(HEADER,event(),evidence())));
        run(2,"squish","--input",file("long.tsv",table(HEADER,event())));
    }

    @Test void archivedSummaryMismatchIsAuditable() throws IOException {
        String source=file("two.tsv",table(HEADER,event(),event("pointA","1:101:+")));
        var before=run(0,"summarize","--input",source);
        var saved=before.resolve(SUMMARY);
        String original=Files.readString(saved);
        assertTrue(original.contains("Found 2 fusion transcript(s)."));
        var result=run(0,"filter","--input",source,"--expected-summary",saved.toString());
        assertEquals(original,Files.readString(saved));
        assertTrue(Files.readString(result.resolve(SUMMARY)).contains("Found 1 fusion transcript(s)."));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("Summary mismatch on 1 line"));
        assertEquals("line\tdifference\n7\tCHANGED\n",Files.readString(result.resolve("summary-differences.tsv")));
        var same=run(0,"summarize","--input",source,"--expected-summary",saved.toString());
        assertEquals("line\tdifference\n",Files.readString(same.resolve("summary-differences.tsv")));
    }
}
