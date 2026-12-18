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

/** Independent human GTF annotation using synthetic junctions and no sequence data. */
class MapSpliceTest {
    @TempDir Path dir;

    private static final String FINAL="fusions_well_annotated.txt";
    private static final String DECISIONS="row\tid\tdecision\tleft_candidates\tright_candidates\toutput_row";
    private static final String ENDS="row\tside\tchromosome\tposition\tstrand\tsupplied\tcandidates\tsymbols\tstatus";
    private static final String HITS="row\tside\tgene_id\tsymbol\tgene_type\texon\tstart\tend\teligible\tselected";

    private static String feature(String kind,String chr,int lo,int hi,String strand,String id,String name,String type) {
        return chr+"\tsynthetic\t"+kind+"\t"+lo+"\t"+hi+"\t.\t"+strand+"\t.\tgene_id \""+id
                +"\"; gene_name \""+name+"\";"+(type.isEmpty()?"":" gene_type \""+type+"\";")+"\n";
    }

    private static final String LEFT=feature("gene","1",10,20,"+","g1.1","A","coding");
    private static final String RIGHT=feature("gene","2",30,40,"-","g2.2","B","coding");
    private static final String GTF=LEFT+RIGHT;
    private static final String OVERLAP=feature("gene","1",5,60,"+","g3.3","C","noncoding");
    private static final String EXON_A=feature("exon","1",10,12,"+","g1.1","A","coding");

    private static String row(String id,String contigs,int x,int y,String strands) {
        String[] f=new String[57];
        Arrays.fill(f,".");
        f[0]=contigs;
        f[1]=""+x;
        f[2]=""+y;
        f[3]=id;
        f[4]="4";
        f[5]=strands;
        return String.join("\t",f);
    }

    private static String evidence(String id) { return row(id,"1~2",10,40,"+-"); }

    private static String change(String line,int field,String value) {
        String[] f=line.split("\t",-1);
        f[field-1]=value;
        return String.join("\t",f);
    }

    private static String labeled(String source,String first,String second) {
        String strands=source.split("\t",-1)[5];
        return source+"\tfrom_fusion\tfusion\t"+strands.charAt(0)+","+strands.charAt(1)
                +"\t"+first+",\t"+second+",\t";
    }

    private Path file(String text,boolean gzip) throws IOException {
        Path file=Files.createTempFile(dir,"test-",gzip?".tsv.gz":".tsv");
        if (!gzip) return Files.writeString(file,text);
        try (var writer=new GZIPOutputStream(Files.newOutputStream(file))) {
            writer.write(text.getBytes(StandardCharsets.UTF_8));
        }
        return file;
    }

    private static String text(Path out,String name) throws IOException {
        return Files.readString(out.resolve(name));
    }

    private Path run(int code,String mode,Path input,Path gtf,String... flags) throws IOException {
        Path out=Files.createTempDirectory(dir,"run").resolve("result");
        var args=new ArrayList<>(List.of(mode,"--input",input.toString(),"--gtf",gtf.toString(),"--out",out.toString()));
        args.addAll(List.of(flags));
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log,true,StandardCharsets.UTF_8)) {
            assertEquals(code,MapSpliceCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        String status=text(out,"analysis-status.json").replaceAll("\\s+","");
        String warnings=text(out,"WARNINGS.md");
        assertTrue(status.contains("\"exit_code\":"+code),status);
        assertFalse(warnings.isBlank());
        if (code!=0) {
            String marker=code==3?"SKIP3":"FAIL2";
            assertTrue(log.toString().contains(marker),log::toString);
            assertTrue(warnings.contains(marker),warnings);
            for (String name:List.of(FINAL,"decisions.tsv","endpoints.tsv","candidates.tsv"))
                assertFalse(Files.exists(out.resolve(name)),name);
        } else {
            assertEquals(DECISIONS,text(out,"decisions.tsv").lines().findFirst().orElse(""));
            assertEquals(ENDS,text(out,"endpoints.tsv").lines().findFirst().orElse(""));
            assertEquals(HITS,text(out,"candidates.tsv").lines().findFirst().orElse(""));
            boolean empty=Files.size(out.resolve(FINAL))==0;
            String expected=empty?"NO_RESULT":"completed";
            assertTrue(status.contains("\"status\":\""+expected+"\""),status);
            if (empty) assertTrue(warnings.contains("NO_RESULT"),warnings);
        }
        return out;
    }

    private Path annotate(String gtf,String... rows) throws IOException {
        return run(0,"annotate",file(String.join("\n",rows)+"\n",false),file(gtf,false));
    }

    private static void decisions(Path out,String... lines) throws IOException {
        assertEquals(List.of(lines),text(out,"decisions.tsv").lines().skip(1).toList());
    }

    @Test void spansAreClosedAtBothEndsAndRowsAreNeitherSortedNorCollapsed() throws IOException {
        String first=change(change(evidence("left"),5,"0"),57,"tag");
        String last=row("right","1~2",20,30,"+-");
        String duplicate=evidence("again");
        var out=annotate(GTF,first,row("before","1~2",9,40,"+-"),last,
                row("after","1~2",21,40,"+-"),duplicate);
        assertEquals(labeled(first,"A","B")+"\n"+labeled(last,"A","B")+"\n"+labeled(duplicate,"A","B")+"\n",
                text(out,FINAL));
        decisions(out,"1\tleft\tKEEP\t1\t1\t1","2\tbefore\tMISSING\t0\t1\t",
                "3\tright\tKEEP\t1\t1\t2","4\tafter\tMISSING\t0\t1\t","5\tagain\tKEEP\t1\t1\t3");
        assertEquals(10,text(out,"endpoints.tsv").lines().skip(1).count());
        assertTrue(text(out,"endpoints.tsv").lines().skip(1).allMatch(l->l.endsWith("\tUNCHECKED")));
    }

    @Test void reverseOrientationUsesOrderedCoordinatesAndStrands() throws IOException {
        String reversed=row("reverse","2~1",40,10,"-+");
        var out=annotate(GTF,reversed,row("wrong-a","1~2",10,40,"--"),row("wrong-b","1~2",10,40,"++"));
        assertEquals(labeled(reversed,"B","A")+"\n",text(out,FINAL));
        decisions(out,"1\treverse\tKEEP\t1\t1\t1","2\twrong-a\tMISSING\t0\t1\t","3\twrong-b\tMISSING\t1\t0\t");
    }

    @Test void outOfOrderAndRepeatedExonsRecordGenomicEdgesOncePerGene() throws IOException {
        String exonB=feature("exon","2",37,40,"-","g2.2","B","coding");
        var out=annotate("# fixture\n"+exonB+EXON_A+GTF+EXON_A,evidence("edges"),
                row("inside","1~2",11,38,"+-"),row("introns","1~2",15,35,"+-"));
        var hits=text(out,"candidates.tsv").lines().skip(1).toList();
        assertEquals(6,hits.size());
        assertTrue(hits.contains("1\tA\tg1.1\tA\tcoding\ttrue\ttrue\tfalse\ttrue\ttrue"));
        assertTrue(hits.contains("1\tB\tg2.2\tB\tcoding\ttrue\tfalse\ttrue\ttrue\ttrue"));
        assertTrue(hits.contains("2\tA\tg1.1\tA\tcoding\ttrue\tfalse\tfalse\ttrue\ttrue"));
        assertTrue(hits.contains("3\tB\tg2.2\tB\tcoding\tfalse\tfalse\tfalse\ttrue\ttrue"));
    }

    @Test void oppositeStrandOverlapsAreIgnored() throws IOException {
        var out=annotate(GTF+feature("gene","1",1,100,"-","other","D","coding"),evidence("r"));
        assertEquals(labeled(evidence("r"),"A","B")+"\n",text(out,FINAL));
        assertFalse(text(out,"candidates.tsv").contains("\tother\t"));
    }

    @Test void sameGeneAndSameSymbolAreExcludedEvenWithDifferentCoordinates() throws IOException {
        String alt=feature("gene","2",30,40,"-","g2.2","A","coding");
        var out=annotate(LEFT+alt,row("self","1~1",10,12,"++"),evidence("alias"));
        decisions(out,"1\tself\tSAME_GENE\t1\t1\t","2\talias\tSAME_GENE\t1\t1\t");
        assertEquals("",text(out,FINAL));
    }

    @Test void overlappingVersionedIdsWithIdenticalSymbolsAreStillAmbiguous() throws IOException {
        var out=annotate(GTF+feature("gene","1",5,11,"+","g1.2","A","coding"),evidence("dup"));
        decisions(out,"1\tdup\tAMBIGUOUS\t2\t1\t");
        String audit=text(out,"candidates.tsv");
        assertTrue(audit.contains("\tg1.1\tA\t"));
        assertTrue(audit.contains("\tg1.2\tA\t"));
        assertEquals("",text(out,FINAL));
    }

    @Test void geneTypesMatchExactlyAndPrecedeExonPreference() throws IOException {
        var source=file(evidence("r")+"\n",false);
        var ref=file(GTF+OVERLAP+feature("exon","1",9,11,"+","g3.3","C","noncoding"),false);
        var all=run(0,"annotate",source,ref,"--gene-types","coding,noncoding");
        decisions(all,"1\tr\tAMBIGUOUS\t2\t1\t");
        var exonic=run(0,"annotate",source,ref,"--prefer-exon");
        assertEquals(labeled(evidence("r"),"C","B")+"\n",text(exonic,FINAL));
        var typed=run(0,"annotate",source,ref,"--gene-types","coding","--prefer-exon");
        assertEquals(labeled(evidence("r"),"A","B")+"\n",text(typed,FINAL));
        decisions(typed,"1\tr\tKEEP\t1\t1\t1");
    }

    @Test void exonPreferenceCannotBreakTiesBetweenTwoExonicOrTwoIntronicHits() throws IOException {
        String gtf=GTF+OVERLAP+EXON_A+feature("exon","1",9,11,"+","g3.3","C","noncoding");
        String rows=evidence("exons")+"\n"+row("introns","1~2",17,40,"+-")+"\n";
        var out=run(0,"annotate",file(rows,false),file(gtf,false),"--prefer-exon");
        decisions(out,"1\texons\tAMBIGUOUS\t2\t1\t","2\tintrons\tAMBIGUOUS\t2\t1\t");
        assertEquals("",text(out,FINAL));
    }

    @Test void gtfWithoutGeneTypeWorksWithoutATypeRestriction() throws IOException {
        var out=annotate(feature("gene","1",10,10,"+","a","A","")+RIGHT,evidence("r"));
        assertEquals(labeled(evidence("r"),"A","B")+"\n",text(out,FINAL));
    }

    @Test void compressedInputsAndExplicitPrefixLeaveSourceFieldsUntouched() throws IOException {
        var input=file(evidence("r")+"\n",true);
        var ref=file("chr"+LEFT+"chr"+RIGHT,true);
        var out=run(0,"annotate",input,ref,"--add-chr");
        assertEquals(labeled(evidence("r"),"A","B")+"\n",text(out,FINAL));
    }

    @Test void prefixIsNeitherGuessedNorAppliedTwice() throws IOException {
        var ref=file("chr"+LEFT+"chr"+RIGHT,false);
        run(2,"annotate",file(evidence("r")+"\n",false),ref);
        run(2,"annotate",file(row("r","chr1~chr2",10,40,"+-")+"\n",false),ref,"--add-chr");
    }

    @Test void oneAbsentContigIsAMissingEndWhenTheOtherContigMatches() throws IOException {
        var out=annotate(GTF,row("missing","1~9",10,40,"+-"));
        decisions(out,"1\tmissing\tMISSING\t1\t0\t");
    }

    @Test void emptyInputProducesNoResultWithEmptyAudits() throws IOException {
        var out=run(0,"annotate",file("",true),file(GTF,false));
        assertEquals("",text(out,FINAL));
        for (String name:List.of("decisions.tsv","endpoints.tsv","candidates.tsv"))
            assertEquals(1,text(out,name).lines().count());
    }

    @Test void auditNeverUsesReportedLabelsToChooseGeneHits() throws IOException {
        String first=evidence("good"),second=evidence("stale");
        String good=labeled(first,"A","B").stripTrailing();
        String mismatch=labeled(second,"Q","B");
        var out=run(0,"audit",file(good+"\n"+mismatch+"\n",true),file(GTF,false));
        var blind=annotate(GTF,first,second);
        assertEquals(text(blind,FINAL),text(out,FINAL));
        assertEquals(text(blind,"decisions.tsv"),text(out,"decisions.tsv"));
        var ends=text(out,"endpoints.tsv").lines().skip(1).toList();
        assertEquals(4,ends.size());
        assertEquals(3,ends.stream().filter(x->x.endsWith("\tEXACT")).count());
        assertTrue(ends.stream().anyMatch(x->x.startsWith("2\tA\t") && x.endsWith("\t1\tA\tDIFFERENT")));
        assertTrue(text(out,"WARNINGS.md").toLowerCase(Locale.ROOT).contains("disagree"));
    }

    @Test void suppliedSymbolAmongOverlapsIsIncludedButStillAmbiguous() throws IOException {
        var input=file(labeled(evidence("r"),"C","B")+"\n",false);
        var out=run(0,"audit",input,file(OVERLAP+GTF,false));
        assertEquals("",text(out,FINAL));
        decisions(out,"1\tr\tAMBIGUOUS\t2\t1\t");
        assertTrue(text(out,"endpoints.tsv").lines().anyMatch(x->x.endsWith("\t2\tA,C\tINCLUDED")));
    }

    @Test void auditAndAnnotateRequireTheirOwnReportWidths() throws IOException {
        var ref=file(GTF,false);
        var raw=evidence("r");
        var annotated=labeled(raw,"A","B");
        run(2,"audit",file(raw+"\n",false),ref);
        run(2,"annotate",file(annotated+"\n",false),ref);
        run(2,"audit",file(annotated+"unexpected\n",false),ref);
    }

    @ParameterizedTest
    @ValueSource(strings={"1=1","1=1~2~3","1=~2","1=1~","2=0","2=-1","3=0","3=3.5","3=NaN",
            "5=-1","5=4.5","6=+","6=+x","6=+-+"})
    void malformedSecondRowDoesNotPublishFirstRow(String edit) throws IOException {
        var tokens=edit.split("=",2);
        String bad=change(evidence("bad"),Integer.parseInt(tokens[0]),tokens[1]);
        run(2,"annotate",file(evidence("ok")+"\n"+bad+"\n",false),file(GTF,false));
    }

    @ParameterizedTest
    @ValueSource(strings={"missing-name","negative","reversed","wrong-strand","orphan","missing-id","empty"})
    void malformedOrIncompleteGtfFailsWithoutOutput(String kind) throws IOException {
        String ref=switch (kind) {
            case "missing-name" -> LEFT.replace("gene_name \"A\";","")+RIGHT;
            case "negative" -> LEFT.replace("\t10\t","\t-1\t")+RIGHT;
            case "reversed" -> LEFT.replace("\t10\t","\t30\t")+RIGHT;
            case "wrong-strand" -> LEFT.replace("\t+\t","\t.\t")+RIGHT;
            case "orphan" -> EXON_A+RIGHT;
            case "missing-id" -> LEFT.replace("gene_id \"g1.1\";","")+RIGHT;
            case "empty" -> "# header only\n";
            default -> throw new AssertionError(kind);
        };
        run(2,"annotate",file(evidence("r")+"\n",false),file(ref,false));
    }

    @Test void unknownTypeCannotResolveATie() throws IOException {
        var unknown=feature("gene","1",5,60,"+","g3.3","C","");
        var out=run(2,"annotate",file(evidence("r")+"\n",false),file(GTF+unknown,false),"--gene-types","coding");
        assertTrue(text(out,"WARNINGS.md").contains("omit --gene-types"));
    }

    @Test void absentExonsCannotResolveATie() throws IOException {
        var out=run(0,"annotate",file(evidence("r")+"\n",false),file(GTF+OVERLAP,false),"--prefer-exon");
        assertTrue(text(out,"WARNINGS.md").contains("no exon rows"));
        decisions(out,"1\tr\tAMBIGUOUS\t2\t1\t");
    }

    @Test void invalidGeneNameDoesNotReachReport() throws IOException {
        var invalid=feature("gene","1",5,60,"+","g3.3","C\u0007D","coding");
        run(2,"annotate",file(evidence("r")+"\n",false),file(RIGHT+invalid,false));
    }

    @Test void missingInputsSkipWithActionableDiagnostics() throws IOException {
        run(3,"annotate",dir.resolve("absent"),file(GTF,false));
        run(3,"annotate",file(evidence("r")+"\n",false),dir.resolve("missing.gtf"));
    }
}
