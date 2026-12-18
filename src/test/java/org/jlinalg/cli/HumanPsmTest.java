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

class HumanPsmTest {
    @TempDir Path dir;
    private static final String FIRST="lu123456";
    private static final String P="sp|P12345|FIRST_HUMAN";
    private static final String Q="sp|Q12345|OTHER_HUMAN";
    private static final String DESIGN="characteristics[organism]\tcharacteristics[phenotype]\t"
            +"characteristics[biological replicate]\tcomment[data file]\tfactor value[phenotype]\n";
    private static final String PUBLISHED="Bait\tPrey\tSpec\tSpecSum\tctrlCounts\n";

    private static String document(String run,String body) {
        return """
                <?xml-stylesheet type="text/xsl" href="ignored.xsl"?>
                <msms_pipeline_analysis xmlns="http://regis-web.systemsbiology.net/pepXML">
                <analysis_summary analysis="Percolator"><peptideprophet_summary min_prob="0.50"/></analysis_summary>
                <msms_run_summary base_name="example\\%1$s_uncalibrated">
                <search_summary base_name="example/%1$s" search_engine="X! Tandem" search_engine_version="MSFragger-3.8">
                <search_database type="AA"/><parameter name="decoy_prefix" value="rev_"/>
                </search_summary>
                %2$s
                </msms_run_summary></msms_pipeline_analysis>
                """.formatted(run,body);
    }

    private static String hit(String run,int scan,String protein,String alternative,String probability,int rejected) {
        String extra=alternative==null?"":"<alternative_protein protein=\""+alternative+"\"/>";
        return """
                <spectrum_query index="%d" spectrum="%s.00%d.00%d.2" start_scan="%d" end_scan="%d"
                    assumed_charge="2" precursor_neutral_mass="801.045">
                <search_result><search_hit peptide="SAMPLEK" hit_rank="1" protein="%s" num_tot_proteins="%d"
                    is_rejected="%d" calc_neutral_pep_mass="801.04" massdiff="0.0049">
                %s
                <search_score name="hyperscore" value="15.25"/><search_score name="expect" value="1.2E-6"/>
                <analysis_result analysis="peptideprophet"><peptideprophet_result probability="%s"/></analysis_result>
                </search_hit></search_result></spectrum_query>
                """.formatted(scan*3,run,scan,scan,scan,scan,protein,alternative==null?1:2,rejected,extra,probability);
    }

    private static String one(String run) { return hit(run,1,P,null,"0.9",0); }
    private Path report(String run) { return dir.resolve("reports/interact-"+run+".pep.xml"); }
    private static void gzip(Path file,String xml) throws IOException {
        try (var out=new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write(xml.getBytes(StandardCharsets.UTF_8));
        }
    }

    private void design(boolean empty) throws IOException {
        Files.createDirectory(dir.resolve("reports"));
        var lines=new ArrayList<String>();
        for (String state:List.of("resting","stimulated"))
            for (String assay:List.of("MED12 IP","IgG IP"))
                for (int replicate=1;replicate<=3;replicate++) {
                    String run="lu"+(123456+lines.size());
                    lines.add("Homo sapiens\t"+state+"\t"+replicate+"\t"+run+".raw\t"+assay+"\n");
                    Files.writeString(report(run),document(run,empty?"":one(run)));
                }
        Files.writeString(dir.resolve("d1"),DESIGN+String.join("",lines));
        Collections.reverse(lines);
        Files.writeString(dir.resolve("d2"),DESIGN+String.join("",lines));
    }

    private Path invoke(int code,String status,String... options) throws IOException {
        Path out=dir.resolve("results");
        var args=new ArrayList<>(List.of("count","--reports",dir.resolve("reports").toString(),
                "--design",dir.resolve("d1").toString(),"--check-design",dir.resolve("d2").toString(),
                "--min-probability","0.9","--out",out.toString()));
        args.addAll(List.of(options));
        var diagnostics=new ByteArrayOutputStream();
        try (var err=new PrintStream(diagnostics,true,StandardCharsets.UTF_8)) {
            assertEquals(code,HumanPsmCli.run(args.toArray(String[]::new),err,err),diagnostics::toString);
        }
        String text=diagnostics.toString(StandardCharsets.UTF_8);
        if (status==null) {
            assertTrue(text.contains("FAIL2"),text);
            return out;
        }
        String result=Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+","");
        assertTrue(result.contains("\"status\":\""+status+"\""),result);
        String warnings=Files.readString(out.resolve("WARNINGS.md"));
        if (code!=0) {
            String marker=code==3?"SKIP3":"FAIL2";
            assertTrue(text.contains(marker),text);
            assertTrue(warnings.contains(marker),warnings);
            for (String file:List.of("proteins.tsv","comparison.tsv","permutations.tsv","runs.tsv","summary.tsv"))
                assertFalse(Files.exists(out.resolve(file)),file);
        } else if (status.equals("NO_RESULT")) assertTrue(warnings.contains("NO_RESULT"),warnings);
        return out;
    }

    @Test void preservesPrimaryOrderAndDecimalResidualWithGappedIndices() throws IOException {
        Path input=dir.resolve("one.xml.gz");
        gzip(input,document(FIRST,one(FIRST)+hit(FIRST,9,Q,P,"0.33",1)));
        var rows=new ArrayList<HumanPsmXml.Psm>();
        HumanPsmXml.read(input,FIRST,rows::add);
        assertEquals(2,rows.size());
        var r=rows.get(1);
        assertEquals(27,r.index());
        assertEquals(9,r.scan());
        assertEquals(2,r.charge());
        assertEquals(FIRST+".009.009.2",r.spectrum());
        assertEquals("SAMPLEK",r.peptide());
        assertEquals(List.of(Q,P),r.proteins());
        assertEquals(0.33,r.probability());
        assertEquals(15.25,r.hyperscore());
        assertEquals(1.2e-6,r.expect());
        assertTrue(r.rejected());
        assertEquals(0.0001,r.residual(),1e-12);
    }

    @ParameterizedTest
    @ValueSource(strings={"namespace","external","wrongRun","engine","version","database","decoy","scan","charge",
            "index","rank","repeatedProtein","assignments","probability","missing","nonfinite","duplicate","secondRun"})
    void rejectsAmbiguousOrMalformedReports(String change) throws IOException {
        String xml=document(FIRST,one(FIRST));
        String changed=switch (change) {
            case "namespace" -> xml.replace("pepXML","other");
            case "external" -> "<!DOCTYPE msms_pipeline_analysis SYSTEM 'urn:blocked'>\n"+xml;
            case "wrongRun" -> xml.replace(FIRST+"_uncalibrated","another");
            case "engine" -> xml.replace("X! Tandem","MSFragger");
            case "version" -> xml.replace("MSFragger-3.8","MSFragger-4.1");
            case "database" -> xml.replace("\"AA\"","\"NA\"");
            case "decoy" -> xml.replace("rev_","decoy_");
            case "scan" -> xml.replace("end_scan=\"1\"","end_scan=\"2\"");
            case "charge" -> xml.replace("assumed_charge=\"2\"","assumed_charge=\"3\"");
            case "index" -> document(FIRST,one(FIRST)+hit(FIRST,2,P,null,"1",0).replace("index=\"6\"","index=\"3\""));
            case "rank" -> xml.replace("hit_rank=\"1\"","hit_rank=\"2\"");
            case "repeatedProtein" -> document(FIRST,hit(FIRST,1,P,P,"1",0));
            case "assignments" -> xml.replace("num_tot_proteins=\"1\"","num_tot_proteins=\"2\"");
            case "probability" -> xml.replace("0.9","1.001");
            case "missing" -> xml.replace("name=\"expect\"","name=\"nextscore\"");
            case "nonfinite" -> xml.replace("15.25","NaN");
            case "duplicate" -> xml.replace("</analysis_result>","<peptideprophet_result probability=\"1\"/></analysis_result>");
            case "secondRun" -> xml.replace("</msms_pipeline_analysis>","<msms_run_summary base_name=\""+FIRST+"\"/></msms_pipeline_analysis>");
            default -> throw new AssertionError(change);
        };
        Path input=Files.writeString(dir.resolve("bad.xml"),changed);
        assertThrows(IOException.class,()->HumanPsmXml.read(input,FIRST,p->{}));
    }

    @Test void countsKeepBoundaryAndSeparateAssignmentsAndExclusions() throws IOException {
        design(false);
        String body=one(FIRST)+hit(FIRST,2,P,Q,"0.95",0)+hit(FIRST,3,P,null,"0.899999",0)
                +hit(FIRST,4,P,null,"1",1)+hit(FIRST,5,P,"rev_"+Q,"1",0)
                +hit(FIRST,6,"rev_"+P,null,"1",0)+hit(FIRST,7,"contam_"+P,null,"1",0);
        Files.delete(report(FIRST));
        gzip(dir.resolve("reports/interact-"+FIRST+".pep.xml.gz"),document(FIRST,body));
        var pub=Files.writeString(dir.resolve("counts.tsv"),PUBLISHED+"R_MED12\tP12345\t1|2|1\t4\t1|1|1\n");
        Path out=invoke(0,"completed","--published",pub.toString());
        var proteins=Files.readAllLines(out.resolve("proteins.tsv"));
        assertEquals("run\taccession\tprimary\tunique\tinclusive",proteins.get(0));
        assertEquals(14,proteins.size());
        assertTrue(proteins.contains(FIRST+"\tP12345\t2\t1\t2"));
        assertTrue(proteins.contains(FIRST+"\tQ12345\t0\t0\t1"));
        assertTrue(proteins.contains("lu123467\tP12345\t1\t1\t1"));
        var comparison=Files.readAllLines(out.resolve("comparison.tsv"));
        assertEquals(7,comparison.size());
        assertTrue(comparison.contains("R_MED12\tP12345\tMED12\tprimary\t1|2|1\t2|1|1\tfalse\ttrue\ttrue\t0"));
        assertTrue(comparison.contains("R_MED12\tP12345\tMED12\tunique\t1|2|1\t1|1|1\tfalse\tfalse\tfalse\t-1"));
        assertTrue(comparison.contains("R_MED12\tP12345\tIgG\tinclusive\t1|1|1\t1|1|1\ttrue\ttrue\ttrue\t0"));
        var permutations=Files.readAllLines(out.resolve("permutations.tsv"));
        assertEquals(37,permutations.size());
        assertTrue(permutations.contains("R_MED12\tMED12\tprimary\t213\t1\t1\t0"));
        assertTrue(permutations.contains("R_MED12\tMED12\tprimary\t123\t1\t0\t2"));
    }

    @Test void noRetainedSpectraAreExplicit() throws IOException {
        design(false);
        for (int i=0;i<12;i++) {
            String run="lu"+(123456+i);
            Files.writeString(report(run),document(run,hit(run,1,P,null,"0.2",0)));
        }
        Path out=invoke(0,"NO_RESULT");
        assertEquals(1,Files.readAllLines(out.resolve("proteins.tsv")).size());
    }

    @Test void missingReplicateCannotMasqueradeAsZero() throws IOException {
        design(false);
        Files.writeString(report(FIRST),document(FIRST,""));
        var pub=Files.writeString(dir.resolve("counts.tsv"),PUBLISHED+"R_MED12\tP12345\t0|1|1\t2\t1|1|1\n");
        invoke(2,"failed","--published",pub.toString());
    }

    @Test void filteredReplicateIsMeasuredAndCanBeCompared() throws IOException {
        design(false);
        Files.writeString(report(FIRST),document(FIRST,hit(FIRST,1,P,null,"0.2",0)));
        var pub=Files.writeString(dir.resolve("counts.tsv"),PUBLISHED+"R_MED12\tP12345\t0|1|1\t2\t1|1|1\n");
        Path out=invoke(0,"completed","--published",pub.toString());
        assertTrue(Files.readAllLines(out.resolve("comparison.tsv")).contains(
                "R_MED12\tP12345\tMED12\tprimary\t0|1|1\t0|1|1\ttrue\ttrue\ttrue\t0"));
    }

    @Test void publishedHeaderAloneIsInvalid() throws IOException {
        design(false);
        var pub=Files.writeString(dir.resolve("counts.tsv"),PUBLISHED);
        invoke(2,"failed","--published",pub.toString());
    }

    @ParameterizedTest
    @ValueSource(strings={"report","design","check","published"})
    void missingInputsSkipAnalysis(String missing) throws IOException {
        design(false);
        if (missing.equals("published")) invoke(3,"skipped","--published",dir.resolve("absent").toString());
        else {
            Files.delete(switch (missing) {
                case "report" -> report("lu123467");
                case "design" -> dir.resolve("d1");
                case "check" -> dir.resolve("d2");
                default -> throw new AssertionError(missing);
            });
            invoke(3,"skipped");
        }
    }

    @ParameterizedTest
    @ValueSource(strings={"empty","names","replicates","species","condition","assay","incomplete","bothFormats","lateError"})
    void invalidDesignOrReportPublishesNoPartialCounts(String change) throws IOException {
        design(false);
        Path check=dir.resolve("d2");
        String d=Files.readString(check);
        switch (change) {
            case "empty" -> Files.writeString(report(FIRST),document(FIRST,""));
            case "names" -> Files.writeString(check,d.replace(FIRST+".raw","lu123457.raw"));
            case "replicates" -> Files.writeString(check,d.replace("\t1\t"+FIRST,"\t2\t"+FIRST));
            case "species" -> Files.writeString(check,d.replaceFirst("Homo sapiens","other"));
            case "condition" -> Files.writeString(check,d.replace("resting","stimulated"));
            case "assay" -> Files.writeString(check,d.replace("IgG IP","MED12 IP"));
            case "incomplete" -> Files.writeString(check,d.substring(0,d.stripTrailing().lastIndexOf('\n')+1));
            case "bothFormats" -> gzip(dir.resolve("reports/interact-"+FIRST+".pep.xml.gz"),document(FIRST,one(FIRST)));
            case "lateError" -> Files.writeString(report("lu123467"),document("lu123467",one(FIRST)));
            default -> throw new AssertionError(change);
        }
        invoke(2,"failed");
    }

    @ParameterizedTest
    @ValueSource(strings={"1|0","1|2|3","1|-1|1"})
    void invalidPublishedTripletOrTotalFailsAfterCounting(String spec) throws IOException {
        design(false);
        var pub=Files.writeString(dir.resolve("counts.tsv"),PUBLISHED+"S_MED12\tP12345\t"+spec+"\t3\t0|1|2\n");
        invoke(2,"failed","--published",pub.toString());
    }

    @Test void invalidOptionGivesActionableFailure() throws IOException {
        design(false);
        invoke(2,null,"--unknown","x");
    }
}
