/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import org.junit.jupiter.params.provider.CsvSource;

import static org.junit.jupiter.api.Assertions.*;

class IbaqSettingsTest {
    @TempDir Path dir;
    private final Map<String,Object> manifest=new LinkedHashMap<>();
    private final List<String> warnings=new ArrayList<>();

    private static final String XML="""
            <MaxQuantParams>
              <maxQuantVersion>2.2.0.0</maxQuantVersion><numThreads>2</numThreads>
              <matchBetweenRuns>False</matchBetweenRuns><ibaq>True</ibaq><quantMode>1</quantMode>
              <ibaqLogFit>True</ibaqLogFit><ibaqChargeNormalization>True</ibaqChargeNormalization>
              <minPepLen>6</minPepLen><peptideFdr>0.01</peptideFdr><proteinFdr>0.01</proteinFdr><siteFdr>0.01</siteFdr>
              <useCounterparts>False</useCounterparts><separateLfq>False</separateLfq>
              <restrictProteinQuantification>True</restrictProteinQuantification>
              <restrictMods><string>Oxidation (M)</string><string>Acetyl (Protein N-term)</string></restrictMods>
              <customProteinQuantification>False</customProteinQuantification>
              <splitProteinGroupsByTaxonomy>False</splitProteinGroupsByTaxonomy><ionCountIntensities>False</ionCountIntensities>
              <fastaFiles><FastaFileInfo><fastaFilePath>C:\\private\\db.fasta</fastaFilePath></FastaFileInfo></fastaFiles>
              <filePaths><string>C:\\private\\a.1.raw</string><string>/private/b.raw</string></filePaths>
              <experiments><string>X</string><string>X</string></experiments>
              <fractions><short>32767</short><short>32767</short></fractions>
              <paramGroupIndices><int>0</int><int>0</int></paramGroupIndices>
              <ptms><boolean>False</boolean><boolean>False</boolean></ptms>
              <referenceChannel><string/><string/></referenceChannel>
              <parameterGroups><parameterGroup>
                <lcmsRunType>Standard</lcmsRunType><lfqMode>1</lfqMode><lfqMinRatioCount>2</lfqMinRatioCount>
                <multiplicity>1</multiplicity><isobaricLabels/><enzymes><string>Trypsin/P</string></enzymes>
                <labelMods><string/></labelMods><neucodeLabels/><timsIsobaricLabels>False</timsIsobaricLabels>
                <variableModifications><string>Phospho (STY)</string></variableModifications><fixedModifications/>
              </parameterGroup></parameterGroups>
            </MaxQuantParams>
            """;
    private static final String PARAMETERS="""
            Parameter\tValue
            Version\t2.2.0.0
            Match between runs\tFalse
            iBAQ\tTrue
            iBAQ log fit\tTrue
            Min. peptide Length\t6
            PSM FDR\t0.01
            Protein FDR\t0.01
            Site FDR\t0.01
            Peptides used for protein quantification\tRazor
            Use only unmodified peptides and\tTrue
            Discard unmodified counterpart peptides\tTrue
            Modifications included in protein quantification\tOxidation (M);Acetyl (Protein N-term)
            Separate LFQ in parameter groups\tFalse
            """;

    private Map<String,String> inputs(String xml,String params) throws IOException {
        Map<String,String> options=new HashMap<>();
        options.put("mqpar",Files.writeString(dir.resolve("private.xml"),xml).toString());
        options.put("parameters",Files.writeString(dir.resolve("private.txt"),params).toString());
        return options;
    }

    private IbaqSettings read(Map<String,String> options) throws IOException {
        return IbaqSettings.read(options,manifest,warnings);
    }

    @Test void twoRunsInOneExperiment() throws IOException {
        var settings=read(inputs(XML,PARAMETERS));
        assertEquals("razor",settings.assignment());
        assertEquals("ge2-or-one",settings.charge());
        settings.checkRun("a.1","X");
        settings.checkRun("a.1","X");
        settings.checkRun("b","X");
        settings.check();
        assertEquals(2,manifest.get("design_runs"));
        assertEquals("2.2.0.0",manifest.get("maxquant_version"));
        assertEquals(true,manifest.get("ibaq_charge_normalization"));
        assertEquals(FollowupSupport.hash(dir.resolve("private.xml")),manifest.get("mqpar_sha256"));
        assertEquals(FollowupSupport.hash(dir.resolve("private.txt")),manifest.get("parameters_sha256"));
        assertFalse(manifest.toString().contains("private"));
        assertFalse(warnings.stream().anyMatch(w->w.contains("INCOMPLETE") || w.contains("private")));
    }

    @Test void uniqueIndependentOfNormalization() throws IOException {
        var options=inputs(XML.replace("<quantMode>1","<quantMode>2")
                        .replace("<ibaqChargeNormalization>True","<ibaqChargeNormalization>False"),
                PARAMETERS.replace("Razor","Unique")+"iBAQ charge normalization\tFalse\n");
        options.put("assignment","unique");
        options.put("charge","all");
        var settings=read(options);
        assertEquals("unique",settings.assignment());
        assertEquals("all",settings.charge());
        assertEquals(false,manifest.get("ibaq_charge_normalization"));
    }

    @Test void rawStemsMustMatchExactExperiment() throws IOException {
        var settings=read(inputs(XML.replace("<string>X</string></experiments>","<string>Y</string></experiments>"),PARAMETERS));
        settings.checkRun("a.1","X");
        settings.checkRun("b","Y");
        for (String raw:List.of("a.1.raw","A.1","b","private")) {
            var ex=assertThrows(IOException.class,()->settings.checkRun(raw,"X"));
            assertFalse(ex.getMessage().contains("private"));
        }
    }

    @Test void absentRunWarning() throws IOException {
        var settings=read(inputs(XML,PARAMETERS));
        settings.checkRun("a.1","X");
        settings.check();
        assertTrue(warnings.stream().anyMatch(w->w.contains("INCOMPLETE")));
    }

    @ParameterizedTest @ValueSource(strings={"mqpar","parameters"})
    void missingOptionFileAndChangedPin(String key) throws IOException {
        var options=inputs(XML,PARAMETERS);
        String path=options.remove(key);
        assertThrows(IOException.class,()->read(options));
        options.put(key,path);
        var settings=read(options);
        Files.writeString(Path.of(path),"changed");
        assertFalse(assertThrows(IOException.class,settings::check).getMessage().contains("private"));
        Files.delete(Path.of(path));
        assertFalse(assertThrows(VariantScoreAnalysis.Unavailable.class,()->read(options)).getMessage().contains("private"));
    }

    @ParameterizedTest @ValueSource(strings={"assignment","charge"})
    void explicitOptionsMustAgree(String key) throws IOException {
        var options=inputs(XML,PARAMETERS);
        options.put(key,key.equals("assignment")?"unique":"lowest-ge2");
        assertTrue(assertThrows(IOException.class,()->read(options)).getMessage().contains("--"+key));
    }

    @ParameterizedTest @ValueSource(strings={"ibaq","ibaqChargeNormalization","ibaqLogFit","useCounterparts",
            "restrictProteinQuantification","restrictMods"})
    void missingOrRepeatedXmlField(String key) {
        String field=XML.substring(XML.indexOf("<"+key+">"),XML.indexOf("</"+key+">")+key.length()+3);
        assertThrows(IOException.class,()->read(inputs(XML.replace(field,""),PARAMETERS)));
        assertThrows(IOException.class,()->read(inputs(XML.replace(field,field+field),PARAMETERS)));
    }

    @ParameterizedTest @ValueSource(strings={"separateLfq","useCounterparts","customProteinQuantification",
            "splitProteinGroupsByTaxonomy","ionCountIntensities","timsIsobaricLabels"})
    void incompatibleOptions(String key) {
        assertThrows(IOException.class,()->read(inputs(XML.replace("<"+key+">False","<"+key+">True"),PARAMETERS)));
    }

    @ParameterizedTest @CsvSource(delimiter='|',value={
            "<quantMode>1|<quantMode>0",
            "<multiplicity>1|<multiplicity>2",
            "<lcmsRunType>Standard|<lcmsRunType>MaxDIA",
            "<ptms><boolean>False|<ptms><boolean>True",
            "<referenceChannel><string/>|<referenceChannel><string>L</string>",
            "<labelMods><string/>|<labelMods><string>Heavy</string>",
            "<neucodeLabels/>|<neucodeLabels><string>Heavy</string></neucodeLabels>",
            "<isobaricLabels/>|<isobaricLabels><IsobaricLabelInfo/></isobaricLabels>",
            "<restrictMods><string>Oxidation (M)</string>|<restrictMods><string>Phospho (STY)</string>",
            "<restrictProteinQuantification>True|<restrictProteinQuantification>False"})
    void unsupportedQuantification(String field,String value) {
        assertTrue(XML.contains(field));
        assertThrows(IOException.class,()->read(inputs(XML.replace(field,value),PARAMETERS)));
    }

    @ParameterizedTest @ValueSource(strings={"Use only unmodified peptides and","Discard unmodified counterpart peptides",
            "iBAQ log fit","iBAQ","Separate LFQ in parameter groups"})
    void conflictingExportFlags(String key) {
        String changed=PARAMETERS.replace(key+"\tTrue",key+"\tFalse");
        if (changed.equals(PARAMETERS)) changed=PARAMETERS.replace(key+"\tFalse",key+"\tTrue");
        String params=changed;
        assertThrows(IOException.class,()->read(inputs(XML,params)));
    }

    @ParameterizedTest @ValueSource(strings={"2.2.0.0","Razor","Oxidation (M)","Acetyl (Protein N-term)"})
    void conflictingExportValues(String value) {
        var ex=assertThrows(IOException.class,()->read(inputs(XML,PARAMETERS.replace(value,"private"))));
        assertFalse(ex.getMessage().contains("private"));
    }

    @Test void rejectDuplicateParameterAndConflictingNormalization() {
        assertThrows(IOException.class,()->read(inputs(XML,PARAMETERS+"iBAQ charge normalization\tFalse\n")));
        assertThrows(IOException.class,()->read(inputs(XML,PARAMETERS+"Discard unmodified counterpart peptides\tTrue\n")));
    }
}
