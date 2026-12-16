/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CbioportalAnalysisTest {
    @TempDir Path dir;
    private Path write(String name,String data) throws IOException {
        Path path=dir.resolve(name);
        Files.createDirectories(path.getParent());
        return Files.writeString(path,data);
    }
    private int run(String op,String dest,String... flags) {
        var args=new ArrayList<>(List.of("cbioportal",op,"--study-dir",dir.toString(),"--out",dir.resolve(dest).toString()));
        args.addAll(List.of(flags));
        try(var sink=new PrintStream(OutputStream.nullOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new),sink,sink);
        }
    }
    @Test void joinsClinicalTablesAndCountsUniquePatientsWithinStrata() throws IOException {
        write("samples.tsv","sample_id\tpatient_id\ns1\tp\ns2\tp\ns3\tq\ns4\tr\n");
        write("clinical-samples.tsv","SAMPLE_ID\tPATIENT_ID\tT\tPURITY\ns1\tp\tA\t60\ns2\tp\tA\t80\ns3\tq\tB\t90\ns4\tr\tA\tNA\n");
        write("clinical-patients.tsv","PATIENT_ID\tSEX\np\tM\nq\tF\nr\tF\n");
        var f=write("filter.tsv","field\toperator\tvalue\nsample.PURITY\tge\t50\nsample.T\tone-of\tA|B\n");
        assertEquals(0,run("clinical-cohort","cohort","--columns","patient.SEX","--group-by","sample.T","--filters",f.toString()));
        assertEquals(List.of("sample.T\tsamples\tpatients","A\t2\t1","B\t1\t1"),Files.readAllLines(dir.resolve("cohort/groups.tsv")));
        assertEquals("4\t4\t3\t2",Files.readAllLines(dir.resolve("cohort/counts.tsv")).get(1));
        assertTrue(Files.readString(dir.resolve("cohort/cohort.tsv")).contains("s2\tp\tM\tA"));
    }
    @Test void reportsNoMatchesAndRejectsBrokenMappings() throws IOException {
        write("samples.tsv","sample_id\tpatient_id\ns1\tp\n");
        write("clinical-samples.tsv","SAMPLE_ID\tPATIENT_ID\tT\ns1\tp\tA\n");
        var f=write("filter.tsv","field\toperator\tvalue\nsample.T\teq\tB\n");
        assertEquals(0,run("clinical-cohort","none","--filters",f.toString()));
        assertTrue(Files.readString(dir.resolve("none/WARNINGS.md")).contains("No samples matched"));
        write("clinical-samples.tsv","SAMPLE_ID\tPATIENT_ID\tT\ns1\tother\tA\n");
        assertEquals(2,run("clinical-cohort","broken","--columns","sample.T"));
        assertFalse(Files.exists(dir.resolve("broken/cohort.tsv")));
    }
    @Test void countsActualMafRowsAndRefusesTruncatedProfiles() throws IOException {
        write("samples.tsv","sample_id\tpatient_id\ns1\tp\ns2\tq\ns3\tr\n");
        String header="stable_id\talteration_type\tdatatype\toutput_path\trows_read\trows_written\n";
        String profile="mutations\tMUTATION_EXTENDED\tMAF\tprofiles/mutations.tsv\t";
        write("profiles.tsv",header+profile+"3\t3\n");
        write("profiles/mutations.tsv","Tumor_Sample_Barcode\tHugo_Symbol\ns1\tTP53\ns1\tTP53\ns2\tMYC\n");
        assertEquals(0,run("clinical-cohort","maf","--mutation-profile","mutations","--min-mutations","2"));
        assertEquals(List.of("sample_id\tpatient_id\tmutation_rows","s1\tp\t2"),Files.readAllLines(dir.resolve("maf/cohort.tsv")));
        write("profiles.tsv",header+profile+"4\t3\n");
        assertEquals(2,run("clinical-cohort","short","--mutation-profile","mutations","--min-mutations","2"));
        assertTrue(Files.readString(dir.resolve("short/WARNINGS.md")).contains("complete profile"));
    }
    @Test void computesFrequenciesFromCoveredSamplesAndUniquePatients() throws IOException {
        write("samples.tsv","sample_id\tpatient_id\ns1\tp1\ns2\tp1\ns3\tp2\ns4\tp3\n");
        write("profiles.tsv","stable_id\talteration_type\tdatatype\toutput_path\trows_read\trows_written\n"
            +"mut\tMUTATION_EXTENDED\tMAF\tprofiles/mut.tsv\t18\t5\n");
        write("gene-matches.tsv","stable_id\trequested_gene\tmatched_rows\nmut\tG\t5\nmut\tB\t0\n");
        write("profiles/mut.tsv","Tumor_Sample_Barcode\tHugo_Symbol\tVariant_Classification\n"
            +"s1\tG\tMissense_Mutation\ns1\tG\tMissense_Mutation\ns2\tG\tMissense_Mutation\ns3\tG\tSilent\ns4\tG\tMissense_Mutation\n");
        Path coverage=write("coverage.tsv","gene\tsample_id\nG\ts1\nG\ts2\nG\ts3\n");
        assertEquals(0,run("mutation-frequency","freq","--genes","G,B","--profile","mut","--coverage",coverage.toString(),"--exclude-classes","Silent"));
        var rows=Files.readAllLines(dir.resolve("freq/frequencies.tsv"));
        assertEquals("G\t3\t2\t"+(2.0/3)+"\t2\t1\t0.5\t3\t1\t1",rows.get(1));
        assertEquals("B\t0\t0\tNA\t0\t0\tNA\t0\t0\t0",rows.get(2));
        assertTrue(Files.readString(dir.resolve("freq/WARNINGS.md")).contains("outside the supplied denominator"));
        assertEquals(2,run("mutation-frequency","badgene","--genes","C","--profile","mut","--coverage",coverage.toString()));
    }
    private Path expressionStudy() throws IOException {
        var ids=new StringBuilder("sample_id\tpatient_id\n");
        var outcomes=new StringBuilder("PATIENT_ID\tT\tE\n");
        for (int i=1;i<=8;i++) {
            ids.append("s"+i+"\tp"+i+"\n");
            if (i<8) outcomes.append("p"+i+"\t"+List.of(2,5,3,4,6,8,9).get(i-1)+"\t"+(i==4?"0:CENSORED":"1:EVENT")+"\n");
        }
        write("samples.tsv",ids.toString());
        write("clinical-patients.tsv",outcomes.toString());
        write("profiles/cap.tsv","Hugo_Symbol\tEntrez_Gene_Id\ts1\ts2\ts3\ts8\nG\t2\t1\t2\t3\t100\n");
        write("profiles/other.tsv","Entrez_Gene_Id\tHugo_Symbol\ts1\ts2\ts4\ts5\ts6\ts7\n2\tG\t100\t150\t1\t2\t3\t4\n");
        return write("order.tsv","assay\tprofile\ncapture\tcap\nother\tother\n");
    }
    private int survival(Path order,String dest,String... extra) {
        var args=new ArrayList<>(List.of("--assays",order.toString(),"--gene","G","--time","T","--event","E","--quantile","0.5"));
        args.addAll(List.of(extra));
        return run("expression-survival",dest,args.toArray(String[]::new));
    }
    @Test void computesPerAssayQuantilesBeforePreferredMeasurementAndPatientJoin() throws IOException {
        Path order=expressionStudy();
        assertEquals(0,survival(order,"fit"));
        var cut=Files.readAllLines(dir.resolve("fit/cutoffs.tsv"));
        assertEquals("capture\tcap\tassayed\t4\t4\t0.5\t2.5",cut.get(1));
        assertEquals("other\tother\tassayed\t6\t6\t0.5\t3.5",cut.get(2));
        var s=Files.readString(dir.resolve("fit/assignments.tsv"));
        assertTrue(s.contains("s1\tp1\tcapture\t2\t1.0\t2.5\tlow"));
        assertTrue(s.contains("s3\tp3\tcapture\t1\t3.0\t2.5\thigh"));
        assertTrue(Files.isRegularFile(dir.resolve("fit/curve.tsv")));
        assertTrue(Files.readString(dir.resolve("fit/coefficients.tsv")).contains("high_vs_low"));
        assertEquals("8\t8\t1\t0\t0\t7",Files.readAllLines(dir.resolve("fit/cohort-counts.tsv")).get(1));
    }
    @Test void cutoffTiesUseHigherPriorityAssayAndDoNotFallBack() throws IOException {
        var order=expressionStudy();
        assertEquals(0,survival(order,"selected","--cutpoint-population","eligible","--at-cutoff","exclude"));
        String table=Files.readString(dir.resolve("selected/assignments.tsv"));
        assertTrue(table.contains("s2\tp2\tcapture\t2\t2.0\t2.0\texclude"));
        assertEquals("8\t8\t1\t0\t1\t6",Files.readAllLines(dir.resolve("selected/cohort-counts.tsv")).get(1));
    }
    @Test void rejectsRepeatedPatientsAndSkipsMissingProfiles() throws IOException {
        var order=expressionStudy();
        Path mapping=dir.resolve("samples.tsv");
        Files.writeString(mapping,Files.readString(mapping).replace("s5\tp5","s5\tp1"));
        assertEquals(2,survival(order,"duplicate"));
        assertTrue(Files.readString(dir.resolve("duplicate/WARNINGS.md")).contains("one independent observation"));
        assertFalse(Files.exists(dir.resolve("duplicate/assignments.tsv")));
        var missing=write("unavailable.tsv","assay\tprofile\nx\tmissing\n");
        assertEquals(3,survival(missing,"absent"));
        assertTrue(Files.readString(dir.resolve("absent/WARNINGS.md")).contains("SKIP3"));
    }
}
