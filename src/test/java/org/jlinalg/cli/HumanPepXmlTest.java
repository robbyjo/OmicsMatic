/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class HumanPepXmlTest {
    @TempDir Path dir;
    private static String xml() {
        var settings="""
                decoy_prefix=rev_
                precursor_mass_lower=-20.0
                precursor_mass_upper=20.0
                precursor_mass_units=1
                calibrate_mass=2
                isotope_error=0/1/2
                mass_offsets=0.0
                search_enzyme_cut_1=KR
                search_enzyme_nocut_1=
                search_enzyme_sense_1=C
                num_enzyme_termini=2
                allowed_missed_cleavage_1=2
                clip_nTerm_M=1
                max_variable_mods_per_peptide=3
                max_variable_mods_combinations=5000
                digest_min_length=7
                digest_max_length=50
                digest_mass_range=500.0 5000.0
                variable_mod_01=15.9949 M 3
                variable_mod_02=42.0106 [^ 1
                add_C_cysteine=57.02146
                output_report_topN=1
                """;
        var params=new StringBuilder();
        for (String s:settings.lines().toList()) {
            String[] kv=s.split("=",-1);
            params.append("<parameter name=\"").append(kv[0]).append("\" value=\"").append(kv[1]).append("\"/>\n");
        }
        return """
                <msms_pipeline_analysis xmlns="http://regis-web.systemsbiology.net/pepXML">
                <msms_run_summary>
                <sample_enzyme name="stricttrypsin"><specificity cut="KR" no_cut="" sense="C"/></sample_enzyme>
                <search_summary precursor_mass_type="monoisotopic" search_engine="X! Tandem" search_engine_version="MSFragger-4.1">
                <search_database type="AA"/>
                <enzymatic_search_constraint min_number_termini="2" max_num_internal_cleavages="2"/>
                <aminoacid_modification aminoacid="C" massdiff="57.02146" mass="160.03065" variable="N"/>
                <aminoacid_modification aminoacid="M" massdiff="15.9949" mass="147.0354" variable="Y"/>
                <terminal_modification massdiff="42.0106" protein_terminus="Y" mass="43.018425" terminus="N" variable="Y"/>
                %s
                </search_summary>
                <spectrum_query index="1" spectrum="test.1" assumed_charge="2" precursor_neutral_mass="572.328212"
                  uncalibrated_precursor_neutral_mass="572.330212">
                <search_result><search_hit peptide="AAAAAAK" protein="first" hit_rank="1" is_rejected="0"
                  num_tot_proteins="2" num_tol_term="2" num_missed_cleavages="0" tot_num_ions="12"
                  num_matched_ions="10" calc_neutral_pep_mass="572.3282" massdiff="0.000012">
                <alternative_protein protein="second"/>
                <search_score name="hyperscore" value="33.01"/>
                <search_score name="nextscore" value="13"/>
                <search_score name="expect" value="2e-6"/>
                </search_hit></search_result></spectrum_query>
                </msms_run_summary>
                </msms_pipeline_analysis>
                """.formatted(params);
    }

    private void run(String xml,String db,int code,String... extra) throws Exception {
        Path source=Files.writeString(dir.resolve("run.xml"),xml);
        Path fasta=Files.writeString(dir.resolve("db.fa"),db);
        var args=new ArrayList<>(List.of("--pepxml",source.toString(),"--fasta",fasta.toString(),
                "--out",dir.resolve("result").toString()));
        args.addAll(List.of(extra));
        assertEquals(code,HumanPrecursorsCli.run(args.toArray(String[]::new)));
        if (code!=0) assertFalse(Files.exists(dir.resolve("result/matches.tsv")));
    }

    private Map<String,String> first() throws Exception {
        var lines=Files.readAllLines(dir.resolve("result/matches.tsv"));
        assertEquals(2,lines.size());
        String[] keys=lines.get(0).split("\t",-1), values=lines.get(1).split("\t",-1);
        assertEquals(keys.length,values.length);
        Map<String,String> row=new TreeMap<>();
        for (int i=0;i<keys.length;i++) row.put(keys[i],values[i]);
        return row;
    }

    private static final String DB=">first\nAAAAAAK\n>second\nAAAAAAK\n";

    @Test void primaryAndAlternative() throws Exception {
        run(xml(),DB,0);
        var row=first();
        assertEquals("2",row.get("same_peptide"));
        assertEquals("1",row.get("primary_protein"));
        assertEquals("1",row.get("alternative_proteins"));
        assertEquals("PRIMARY",row.get("result"));
        assertEquals(0,Double.parseDouble(row.get("error_ppm")),1e-10);
        assertEquals(2e-6,Double.parseDouble(row.get("expect")));
    }
    @Test void missingPrimaryIsNotSilentlyReassigned() throws Exception {
        run(xml(),">second\nAAAAAAK\n",0);
        assertEquals("OTHER_PROTEIN",first().get("result"));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("lack the primary"));
    }
    @Test void outOfWindowKept() throws Exception {
        run(xml().replace("572.328212","573.9"),DB,0);
        assertEquals("OUTSIDE_WINDOW",first().get("result"));
    }
    @Test void modifiedPeptideAndInitialAcetylation() throws Exception {
        String mod="""
                <modification_info mod_nterm_mass="43.018425">
                  <mod_aminoacid_mass position="1" mass="147.0354"/>
                  <mod_aminoacid_mass position="2" mass="160.03065"/>
                </modification_info>
                """;
        double mass=572.328212+131.040485+160.030645-2*71.037114+42.0106+15.9949;
        run(xml().replace("AAAAAAK","MCAAAAK").replace("572.328212",String.format(Locale.ROOT,"%.6f",mass))
                .replace("<alternative_protein",mod+"<alternative_protein"),">first\nMCAAAAK\n>second\nKMCAAAAK\n",0);
        var row=first();
        assertEquals("1",row.get("primary_protein"));
        assertEquals("0",row.get("alternative_proteins"));
        assertEquals(mass,Double.parseDouble(row.get("calculated_mass")),1e-9);
    }
    @Test void versionSpecificMiddlePair() {
        assertEquals("MFECDBA",HumanPrecursorSearch.philosopher511("MABCDEF"));
        assertEquals("MEDCBA",HumanPrecursorSearch.philosopher511("MABCDE"));
        assertEquals("EDCBA",HumanPrecursorSearch.philosopher511("ABCDE"));
        assertEquals("M",HumanPrecursorSearch.philosopher511("M"));
        assertEquals("MAC",HumanPrecursorSearch.philosopher511("MAC"));
    }
    @Test void requireFullReversePairs() throws Exception {
        run(xml(),">first\nAAAAAAK\n>rev_first\nAAGGAAK\n",2,"--decoys","philosopher-5.1.1");
    }
    @Test void preserveInputDecoysByDefault() throws Exception {
        run(xml(),">first\nAAAAAAK\n>rev_first\nAAAAAAK\n",0);
        assertEquals("1",first().get("decoy_candidates"));
    }
    @Test void preventProfileOverride() throws Exception { run(xml(),DB,2,"--ppm","10"); }
    @Test void rejectDtd() throws Exception { run("<!DOCTYPE msms_pipeline_analysis>\n"+xml(),DB,2); }

    @ParameterizedTest
    @ValueSource(strings={"MSFragger-4.1","stricttrypsin","add_C_cysteine","0/1/2","precursor_mass_upper",
            "digest_min_length","hyperscore","num_tot_proteins","massdiff","hit_rank","num_tol_term","assumed_charge"})
    void rejectIncompatibleProfileOrMissingData(String token) throws Exception {
        run(xml().replace(token,"replaced"),DB,2);
    }
    @Test void malformedModifications() throws Exception {
        run(xml().replace("<alternative_protein","<modification_info><mod_aminoacid_mass position=\"1\""+
                " mass=\"147.0354\"/></modification_info><alternative_protein"),DB,2);
    }

    @Test void residueFilterPrecedesWaterAndFixedMassOnlyWhenRequested() throws Exception {
        String xml=xml().replace("AAAAAAK","CGGGGGG")
                .replace("572.328212","520.1700")
                .replace("<alternative_protein","<modification_info><mod_aminoacid_mass position=\"1\""+
                        " mass=\"160.03065\"/></modification_info><alternative_protein");
        run(xml,">first\nCGGGGGG\n",0,"--mass-basis","residues");
        assertEquals("0",first().get("target_candidates"));
    }
    @Test void ilEquivalentIsSeparateFromExact() throws Exception {
        run(xml().replace("AAAAAAK","IAAAAAK").replace("572.328212","614.375162"),
                ">first\nIAAAAAK\n>second\nLAAAAAK\n",0);
        var hit=first();
        assertEquals("1",hit.get("primary_protein"));
        assertEquals("0",hit.get("alternative_ids"));
        assertEquals("1",hit.get("isobaric_alternative_ids"));
        assertEquals("1",hit.get("same_peptide"));
    }
    @Test void rejectUnknownMassBasis() throws Exception {
        run(xml(),DB,2,"--mass-basis","unknown");
    }
}
