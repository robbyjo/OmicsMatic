/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class MaxQuantExportsTest {
    @TempDir Path dir;
    private final List<String> warnings=new ArrayList<>();
    private final Map<String,Object> metadata=new HashMap<>();

    private static final String PARAMS="\ufeffParameter\tValue\nVersion\t2.4.7.0\nUser name\tPRIVATE\n"
            +"Match between runs\tFalse\niBAQ\tTrue\nMin. peptide Length\t7\nPSM FDR\t0.010\n"
            +"Protein FDR\t1E-2\nSite FDR\t0.02\nPeptides used for protein quantification\tRazor\n"
            +"Include contaminants\tTrue\nInclude contaminants\tTrue\n";
    private static final String HEADER="\ufeffRaw file\tExperiment\tFraction\tEnzyme\tVariable modifications\tFixed modifications"
            +"\tLC-MS run type\tMultiplicity\tMS\tMS/MS\tMS/MS Identified\tMS/MS Submitted\n";
    private static final String A="A\tx\t1\tTrypsin/P;LysC\tOxidation (M)\tCarbamidomethyl (C)\tStandard\t1\t100\t60\t65\t80\n";
    private static final String B="B\ty\t\tTrypsin\t\t\tTIMS-DDA\t1\t200\t70\t28\t90\n";
    private static final String TOTAL="Total"+"\t".repeat(8)+"300\t130\t93\t170\n";
    private static final String SUMMARY=HEADER+B+A+TOTAL;

    private MaxQuantDesign design() {
        var first=new MaxQuantDesign.Run("A.raw","A","x",1,0,false,"");
        var second=new MaxQuantDesign.Run("B.d","B","y",Short.MAX_VALUE,1,false,"");
        var a=new MaxQuantDesign.Group("Standard",1,2,1,0,"Trypsin/P;LysC","Oxidation (M)","Carbamidomethyl (C)");
        var b=new MaxQuantDesign.Group("TIMS-DDA",0,1,1,0,"Trypsin","","");
        return new MaxQuantDesign(null,"2.4.7.0",4,List.of(first,second),List.of(a,b),List.of("ref.fasta"),
                Map.of("ibaq","True","ibaqChargeNormalization","True","quantMode","1","minPepLen","7",
                        "matchBetweenRuns","False","peptideFdr","0.01","proteinFdr","0.01","siteFdr","0.02"));
    }

    private void compare(String parameters,String summary) throws IOException {
        Path p=parameters==null ? null : Files.writeString(dir.resolve("parameters.txt"),parameters);
        Path s=summary==null ? null : Files.writeString(dir.resolve("summary.txt"),summary);
        MaxQuantExports.compare(design(),p,s,dir,metadata,warnings);
    }

    private void fails(String parameters,String summary) {
        var failure=assertThrows(IOException.class,()->compare(parameters,summary));
        assertFalse(failure.getMessage().contains("PRIVATE"));
        assertFalse(Files.exists(dir.resolve("qc.tsv")));
    }

    @Test void verifiesCountsAcrossGroupsAndOutputsInDesignOrder() throws IOException {
        compare(PARAMS,SUMMARY.replace("\n","\r\n"));
        assertEquals(List.of("raw_file\tms\tmsms\tmsms_id","A\t100\t60\t65","B\t200\t70\t28"),
                Files.readAllLines(dir.resolve("qc.tsv")));
        assertEquals(8,metadata.get("parameters_checked"));
        assertEquals(2,metadata.get("summary_rows"));
        assertTrue(warnings.isEmpty());
        assertFalse(metadata.toString().contains("PRIVATE"));
    }

    @Test void parameterOnly() throws IOException {
        compare(PARAMS+"iBAQ charge normalization\tTRUE\n",null);
        assertEquals(9,metadata.get("parameters_checked"));
        assertEquals(0,metadata.get("summary_rows"));
        assertFalse(Files.exists(dir.resolve("qc.tsv")));
    }

    @Test void noExports() throws IOException {
        compare(null,null);
        assertEquals(0,metadata.get("parameters_checked"));
        assertEquals(0,metadata.get("summary_rows"));
    }

    @Test void unsupportedFieldsAndMissingTotal() throws IOException {
        compare(null,"Raw file\tMS/MS identified\nA\t10\nB\t0\n");
        assertEquals(List.of("raw_file\tms\tmsms\tmsms_id","A\tNA\tNA\t10","B\tNA\tNA\t0"),
                Files.readAllLines(dir.resolve("qc.tsv")));
        assertTrue(warnings.stream().anyMatch(t->t.contains("Total")));
        assertTrue(warnings.stream().anyMatch(t->t.contains("Fraction")));
        assertTrue(warnings.stream().anyMatch(t->t.contains("Experiment")));
    }

    @ParameterizedTest @ValueSource(strings={"Version","Match between runs","iBAQ","Min. peptide Length",
            "PSM FDR","Protein FDR","Site FDR","Peptides used for protein quantification"})
    void missingParameters(String key) {
        fails(PARAMS.replace(key+"\t","Missing\t"),null);
    }

    @ParameterizedTest @ValueSource(strings={"2.4.7.0","False","iBAQ\tTrue","7\n","0.010","1E-2","0.02","Razor"})
    void inconsistentSettings(String token) {
        fails(PARAMS.replace(token,token+"PRIVATE"),SUMMARY);
    }

    @ParameterizedTest @ValueSource(strings={"Version\t2.4.7.0","Include contaminants\tFalse",
            "iBAQ charge normalization\tFalse","Extra\tValue\tPRIVATE","MissingTab","\tPRIVATE"})
    void malformedParameters(String extra) {
        fails(PARAMS+extra+"\n",null);
    }

    @ParameterizedTest @ValueSource(strings={"A\tx","\tx\t1","\t1\tTrypsin/P","Trypsin/P;LysC","Oxidation (M)",
            "Carbamidomethyl (C)","Standard","Standard\t1","100","60","65","80","300","130","93","170"})
    void summaryFieldMismatch(String field) {
        fails(null,SUMMARY.replace(field,field+"PRIVATE"));
    }

    @ParameterizedTest @ValueSource(strings={"0","75","94","-1","1e3","NaN","9223372036854775808"})
    void identifiedTotalMustBeExactNonnegativeInteger(String value) {
        fails(null,SUMMARY.replace("\t93\t","\t"+value+"\t"));
    }

    @Test void identifiedCannotExceedSubmitted() {
        fails(null,(HEADER+A+B).replace("65\t80","81\t80"));
    }

    @Test void missingRun() { fails(null,HEADER+A); }
    @Test void repeatedRun() { fails(null,HEADER+A+A+B); }
    @Test void repeatedTotal() { fails(null,SUMMARY+TOTAL); }
    @Test void wrongHeader() { fails(null,SUMMARY.replace("Raw file","PRIVATE")); }
    @Test void duplicateHeader() { fails(null,SUMMARY.replace("MS/MS Submitted","MS/MS identified")); }
    @Test void invalidWidth() { fails(null,HEADER+A+B+"Total\t93\n"); }
    @Test void countOverflow() { fails(null,(HEADER+A+B).replace("\t100\t","\t9223372036854775807\t")); }
    @Test void noSummaryRows() { fails(null,HEADER); }
}
