/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.function.IntFunction;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

/** P032-shaped artificial reports. No search engine or external input is needed. */
class HumanPsmQvalueTest {
    @TempDir Path dir;
    private static final String P="sp|P12345|FIRST_HUMAN", Q="sp|Q12345|OTHER_HUMAN";
    private static final String D="rev_"+P;
    private static final String SDRF="characteristics[organism]\tcharacteristics[phenotype]\t"
            +"characteristics[biological replicate]\tcomment[data file]\tfactor value[phenotype]\n";
    private static final String TRIPLETS="Bait\tPrey\tSpec\tSpecSum\tctrlCounts\n"
            +"R_MED12\tP12345\t1|1|1\t3\t1|1|1\n";
    private static final String CURVE="pool\tscore\ttargets\tdecoys\tcumulative_targets\tcumulative_decoys\tfdr\tq";

    private record Hit(String protein,String alt,boolean rejected,String probability,int hyper,String expect) {
        String xml(String run,int scan) {
            String alternative=alt==null ? "" : "<alternative_protein protein=\""+alt+"\"/>";
            return """
                    <spectrum_query index="%d" spectrum="%s.%d.%d.2" start_scan="%d" end_scan="%d"
                        assumed_charge="2" precursor_neutral_mass="801.045">
                    <search_result><search_hit hit_rank="1" protein="%s" peptide="SAMPLEK" num_tot_proteins="%d"
                        is_rejected="%d" calc_neutral_pep_mass="801.04" massdiff="0.005">
                    %s
                    <search_score name="hyperscore" value="%d"/><search_score name="expect" value="%s"/>
                    <analysis_result analysis="peptideprophet"><peptideprophet_result probability="%s"/></analysis_result>
                    </search_hit></search_result></spectrum_query>
                    """.formatted(scan*3,run,scan,scan,scan,scan,protein,alt==null ? 1 : 2,
                            rejected ? 1 : 0,alternative,hyper,expect,probability);
        }
    }

    private static Hit hit(String protein,String p) {return new Hit(protein,null,false,p,12,"1e-5");}
    private static String run(int i) {return "lu"+(123456+i);}
    private Path report(int i) {return dir.resolve("reports/interact-"+run(i)+".pep.xml");}

    private void reports(IntFunction<List<Hit>> data) throws IOException {
        Files.createDirectory(dir.resolve("reports"));
        var rows=new ArrayList<String>();
        for (int i=0;i<12;i++) {
            String name=run(i);
            rows.add("Homo sapiens\t"+(i<6 ? "resting" : "stimulated")+"\t"+(i%3+1)+"\t"+name
                    +".raw\t"+(i%6<3 ? "MED12" : "IgG")+" IP\n");
            StringBuilder hits=new StringBuilder();
            int scan=0;
            for (var h:data.apply(i)) hits.append(h.xml(name,++scan));
            Files.writeString(report(i),"""
                    <msms_pipeline_analysis xmlns="http://regis-web.systemsbiology.net/pepXML">
                    <analysis_summary analysis="Percolator"><peptideprophet_summary min_prob="0.50"/></analysis_summary>
                    <msms_run_summary base_name="%1$s_uncalibrated">
                    <search_summary base_name="%1$s" search_engine="X! Tandem" search_engine_version="MSFragger-3.8">
                    <search_database type="AA"/><parameter name="decoy_prefix" value="rev_"/>
                    </search_summary>
                    %2$s
                    </msms_run_summary></msms_pipeline_analysis>
                    """.formatted(name,hits));
        }
        Files.writeString(dir.resolve("design.tsv"),SDRF+String.join("",rows));
        Collections.reverse(rows);
        Files.writeString(dir.resolve("check.tsv"),SDRF+String.join("",rows));
    }

    private List<String> args(String score,String scope,String correction,String cutoff) {
        return new ArrayList<>(List.of("qvalue","--reports",dir.resolve("reports").toString(),
                "--design",dir.resolve("design.tsv").toString(),"--check-design",dir.resolve("check.tsv").toString(),
                "--score",score,"--scope",scope,"--correction",correction,"--max-q",cutoff,
                "--out",dir.resolve("results").toString()));
    }
    private List<String> defaults() {return args("probability","run","none","0.01");}
    private void published(List<String> options) throws IOException {
        options.addAll(List.of("--published",Files.writeString(dir.resolve("published.tsv"),TRIPLETS).toString()));
    }

    private Path invoke(List<String> options,int code,String status) throws IOException {
        var bytes=new ByteArrayOutputStream();
        try (var log=new PrintStream(bytes,true,StandardCharsets.UTF_8)) {
            int actual=HumanPsmCli.run(options.toArray(String[]::new),log,log);
            assertEquals(code,actual,bytes.toString(StandardCharsets.UTF_8));
        }
        String text=bytes.toString(StandardCharsets.UTF_8);
        Path out=dir.resolve("results");
        if (code!=0) {
            String marker=code==3 ? "SKIP3" : "FAIL2";
            assertTrue(text.contains(marker),text);
            for (String table:List.of("curve","pools","spectra","proteins","comparison","permutations","summary","runs"))
                assertFalse(Files.exists(out.resolve(table+".tsv")),table);
        }
        if (status!=null) {
            String state=Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+","");
            assertTrue(state.contains("\"status\":\""+status+"\""),state);
            String warnings=Files.readString(out.resolve("WARNINGS.md"));
            if (code!=0) assertTrue(warnings.contains(code==3 ? "SKIP3" : "FAIL2"),warnings);
            if (status.equals("NO_RESULT")) {
                assertTrue(warnings.contains(status),warnings);
                assertEquals(1,Files.readAllLines(out.resolve("proteins.tsv")).size());
            }
        }
        return out;
    }

    private static List<String[]> records(Path out,String table) throws IOException {
        var lines=Files.readAllLines(out.resolve(table+".tsv"));
        if (table.equals("curve")) assertEquals(CURVE,lines.get(0));
        if (table.equals("spectra")) assertTrue(lines.get(0).endsWith("\tdecision\tpool\tscore\tq"),lines.get(0));
        return lines.stream().skip(1).map(x->x.split("\t",-1)).toList();
    }

    private static String[] firstRun(List<String[]> spectra,int scan) {
        var rows=spectra.stream().filter(a->a[0].equals(run(0)) && Integer.parseInt(a[3])==scan).toList();
        assertEquals(1,rows.size());
        return rows.get(0);
    }

    @Test void pooledCountsWholeTiesThenTakesMinimumAcrossAllWorseThresholds() throws IOException {
        reports(i->List.of(hit(P,"0.98"),hit(i%2==0 ? D : Q,"0.90"),hit(i%2==0 ? Q : D,"9e-1"),
                hit(P,"0.80"),hit(D,"0.70"),hit(D,"0.70"),hit(P,"0.60")));
        Path out=invoke(args("probability","pooled","none","0.4"),0,"completed");
        var pools=records(out,"pools");
        assertEquals(1,pools.size());
        assertArrayEquals(new String[]{"pooled","48","36","5","36","0.8","OK"},pools.get(0));
        var curve=records(out,"curve");
        assertEquals(5,curve.size());
        double[][] expected={
                {0.98,12,0,12,0,0,0},
                {0.90,12,12,24,12,0.5,1.0/3},
                {0.80,12,0,36,12,1.0/3,1.0/3},
                {0.70,0,24,36,36,1,0.75},
                {0.60,12,0,48,36,0.75,0.75}
        };
        for (int i=0;i<expected.length;i++) {
            var row=curve.get(i);
            assertEquals("pooled",row[0]);
            assertArrayEquals(expected[i],Arrays.stream(row).skip(1).mapToDouble(Double::parseDouble).toArray(),1e-12);
        }
        var spectra=records(out,"spectra");
        assertEquals(84,spectra.size());
        for (var record:spectra) {
            assertEquals(curve.get(0)[0],record[12]);
            assertEquals(Double.parseDouble(record[7]),Double.parseDouble(record[13]));
            if (Double.parseDouble(record[13])==0.9) assertEquals(1.0/3,Double.parseDouble(record[14]),1e-12);
        }
        assertEquals(36,spectra.stream().filter(r->r[11].equals("kept")).count());
        assertEquals(36,spectra.stream().filter(r->r[11].equals("decoy")).count());
        assertEquals(12,spectra.stream().filter(r->r[11].equals("above_q")).count());
    }

    @ParameterizedTest @ValueSource(strings={"probability","hyperscore","expect"})
    void rankingUsesTheSelectedScoreAndItsDirection(String score) throws IOException {
        reports(i->List.of(new Hit(P,null,false,"0.95",10,"1e-4"),
                           new Hit(Q,null,false,"0.60",50,"1e-2"),
                           new Hit(D,null,false,"0.70",20,"1e-3")));
        Path out=invoke(args(score,"run","none","0"),0,"completed");
        var spectra=records(out,"spectra");
        int best=score.equals("hyperscore") ? 2 : 1;
        var kept=firstRun(spectra,best);
        assertEquals("kept",kept[11]);
        assertEquals(run(0),kept[12]);
        assertEquals(0.0,Double.parseDouble(kept[14]));
        assertEquals("above_q",firstRun(spectra,3-best)[11]);
        assertEquals("decoy",firstRun(spectra,3)[11]);
        double value=switch(score) {
            case "hyperscore" -> 50;
            case "expect" -> 0.0001;
            default -> 0.95;
        };
        assertEquals(value,Double.parseDouble(kept[13]));
        assertEquals(36,records(out,"curve").size());
    }

    @Test void plusOneAppliedOncePerWholeRunWithInclusiveCutoff() throws IOException {
        reports(i->List.of(hit(P,"1"),hit(Q,"0.90"),hit(D,"0.70")));
        Path out=invoke(args("probability","run","plus-one","0.5"),0,"completed");
        var spectra=records(out,"spectra");
        assertEquals(12,spectra.stream().map(r->r[12]).distinct().count());
        assertEquals(24,spectra.stream().filter(r->r[11].equals("kept")).count());
        for (int scan:List.of(1,2)) assertEquals(0.5,Double.parseDouble(firstRun(spectra,scan)[14]));
        for (var row:records(out,"curve")) {
            double p=Double.parseDouble(row[1]);
            assertEquals(p==0.9 ? 0.5 : 1.0,Double.parseDouble(row[6]));
            assertEquals(p==0.7 ? 1.0 : 0.5,Double.parseDouble(row[7]));
        }
    }

    @Test void correctionUsesPooledPopulationRatherThanTwelvePseudocounts() throws IOException {
        reports(i->List.of(hit(P,"1"),hit(D,"0.5")));
        Path out=invoke(args("probability","pooled","plus-one","0.1"),0,"completed");
        assertEquals(1.0/12,Double.parseDouble(firstRun(records(out,"spectra"),1)[14]),1e-12);
        assertEquals(13,Files.readAllLines(out.resolve("proteins.tsv")).size());
    }

    @Test void exclusionPrecedenceAndSharedTargetCounts() throws IOException {
        reports(i->List.of(new Hit(P,Q,false,"0.9",50,"0"),
                new Hit(D,"rev_"+Q,false,"0.6",5,"0.1"),
                new Hit(P,D,false,"1",100,"0"),
                new Hit(D,Q,false,"1",100,"0"),
                new Hit(P,"contam_"+Q,false,"1",100,"0"),
                hit("rev_contam_"+P,"1"),
                new Hit(D,P,true,"1",100,"0"),
                new Hit("rev_contam_"+Q,D,false,"1",100,"0")));
        var options=defaults();
        published(options);
        Path out=invoke(options,0,"completed");
        var spectra=records(out,"spectra");
        String[] decisions={"kept","decoy","mixed","mixed","contaminant","contaminant","rejected","contaminant"};
        for (int i=0;i<decisions.length;i++) {
            var row=firstRun(spectra,i+1);
            assertEquals(decisions[i],row[11]);
            if (i>1) assertEquals("NA",row[14]);
        }
        var curve=records(out,"curve");
        assertEquals(24,curve.size());
        assertTrue(curve.stream().allMatch(r->Integer.parseInt(r[2])+Integer.parseInt(r[3])==1));
        var proteins=Files.readAllLines(out.resolve("proteins.tsv"));
        assertEquals(25,proteins.size());
        assertTrue(proteins.contains(run(0)+"\tP12345\t1\t0\t1"));
        assertTrue(proteins.contains(run(0)+"\tQ12345\t0\t0\t1"));
        assertTrue(Files.readAllLines(out.resolve("comparison.tsv")).contains(
                "R_MED12\tP12345\tMED12\tprimary\t1|1|1\t1|1|1\ttrue\ttrue\ttrue\t0"));
    }

    @Test void unestimableRunCannotBeComparedAsAMeasuredZero() throws IOException {
        reports(i->i==0 ? List.of(hit(P,"1")) : List.of(hit(P,"1"),hit(D,"0.6")));
        var options=defaults();
        published(options);
        Path out=invoke(options,0,"completed");
        var row=firstRun(records(out,"spectra"),1);
        assertEquals("unestimable",row[11]);
        assertEquals("NA",row[14]);
        assertTrue(Files.readAllLines(out.resolve("pools.tsv")).contains(
                run(0)+"\t1\t0\t1\t0\tNA\tUNESTIMABLE"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("UNESTIMABLE"));
        assertEquals(12,Files.readAllLines(out.resolve("proteins.tsv")).size());
        assertFalse(Files.exists(out.resolve("comparison.tsv")));
        assertFalse(Files.exists(out.resolve("permutations.tsv")));
    }

    @Test void pooledDecoysCanInformATargetOnlyRun() throws IOException {
        reports(i->i==0 ? List.of(hit(P,"1")) : List.of(hit(P,"1"),hit(D,"0.6")));
        Path out=invoke(args("probability","pooled","none","0"),0,"completed");
        assertEquals("kept",firstRun(records(out,"spectra"),1)[11]);
        assertEquals(13,Files.readAllLines(out.resolve("proteins.tsv")).size());
    }

    @ParameterizedTest @ValueSource(strings={P,D})
    void oneSidedInputCannotClaimZeroError(String protein) throws IOException {
        reports(i->List.of(hit(protein,"1")));
        Path out=invoke(args("probability","pooled","none","1"),0,"NO_RESULT");
        for (var row:records(out,"spectra")) assertEquals("NA",row[14]);
        for (var row:records(out,"curve")) assertEquals("NA",row[7]);
    }

    @Test void higherScoringDecoyHasUndefinedRawFdrButAValidSuffixEstimate() throws IOException {
        reports(i->List.of(hit(D,"1"),hit(P,"0.95"),hit(Q,"0.9")));
        Path out=invoke(args("probability","pooled","none","0.5"),0,"completed");
        var curve=records(out,"curve");
        assertEquals(3,curve.size());
        assertEquals("NA",curve.get(0)[6]);
        for (var row:curve) assertEquals(0.5,Double.parseDouble(row[7]));
        assertEquals(24,records(out,"spectra").stream().filter(row->row[11].equals("kept")).count());
    }

    @Test void tiedDecoysDoNotGetClippedToTheMaximumCutoff() throws IOException {
        reports(i->List.of(hit(P,"1"),hit(D,"1"),hit(D,"1")));
        Path out=invoke(args("probability","run","none","1"),0,"NO_RESULT");
        var spectra=records(out,"spectra");
        assertEquals("above_q",firstRun(spectra,1)[11]);
        for (var row:spectra) assertEquals(2.0,Double.parseDouble(row[14]));
        for (var row:records(out,"curve")) assertEquals(2.0,Double.parseDouble(row[6]));
    }

    @Test void signedZeroScoresFormOneTieAtAnInclusiveUpperBound() throws IOException {
        reports(i->List.of(new Hit(P,null,false,"0.9",20,"-0.0"),new Hit(D,null,false,"0.6",10,"0")));
        Path out=invoke(args("expect","pooled","none","1"),0,"completed");
        assertEquals(1,records(out,"curve").size());
        var spectra=records(out,"spectra");
        assertEquals(12,spectra.stream().filter(r->r[11].equals("kept")).count());
        for (var row:spectra) assertEquals(1.0,Double.parseDouble(row[14]));
    }

    @Test void missingReportSkipsWithoutPartialFiles() throws IOException {
        reports(i->List.of(hit(P,"1"),hit(D,"0.6")));
        Files.delete(report(11));
        invoke(defaults(),3,"skipped");
    }

    @Test void malformedLastReportFailsWithoutPartialFiles() throws IOException {
        reports(i->List.of(hit(P,"1"),hit(D,i==11 ? "NaN" : "0.6")));
        invoke(defaults(),2,"failed");
    }

    @ParameterizedTest @ValueSource(strings={"--score","--scope","--correction","--max-q"})
    void eachStatisticalOptionIsMandatory(String key) throws IOException {
        reports(i->List.of(hit(P,"1"),hit(D,"0.6")));
        var options=defaults();
        int start=options.indexOf(key);
        options.subList(start,start+2).clear();
        invoke(options,2,null);
    }

    @ParameterizedTest @ValueSource(strings={"--score q","--scope all","--correction plus","--max-q -1",
            "--max-q 1.0001","--max-q 1.00000000000000001","--max-q 1e-400","--max-q Infinity",
            "--max-q NaN","--min-probability 0.5"})
    void rejectsUnknownRulesAndLegacyPrefilter(String option) throws IOException {
        reports(i->List.of(hit(P,"1"),hit(D,"0.6")));
        String[] pair=option.split(" ");
        var options=defaults();
        int index=options.indexOf(pair[0]);
        if (index<0) options.addAll(List.of(pair));
        else options.set(index+1,pair[1]);
        invoke(options,2,null);
    }
}
