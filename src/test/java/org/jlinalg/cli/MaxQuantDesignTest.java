/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.*;

import static org.junit.jupiter.api.Assertions.*;

class MaxQuantDesignTest {
    @TempDir Path dir;
    private static final String GROUP="""
            <parameterGroup>
              <lcmsRunType>Reporter ion MS2</lcmsRunType>
              <lfqMode>0</lfqMode><lfqMinRatioCount>2</lfqMinRatioCount><multiplicity>1</multiplicity>
              <isobaricLabels><IsobaricLabelInfo/><IsobaricLabelInfo/></isobaricLabels>
              <enzymes><string>Trypsin/P</string><string>LysC</string></enzymes>
              <variableModifications><string>Oxidation (M)</string><string>Acetyl (Protein N-term)</string></variableModifications>
              <fixedModifications/>
            </parameterGroup>
            """;
    private static final String XML="""
            <MaxQuantParams xmlns:xsd="http://www.w3.org/2001/XMLSchema">
              <maxQuantVersion>1.6.14.0</maxQuantVersion><numThreads>4</numThreads>
              <matchBetweenRuns>False</matchBetweenRuns><ibaq>True</ibaq><quantMode>2</quantMode>
              <minPepLen>7</minPepLen><peptideFdr>0.01</peptideFdr><proteinFdr>1E-2</proteinFdr><siteFdr>0.05</siteFdr>
              <fastaFiles>
                <FastaFileInfo><fastaFilePath>C:\\Private\\human database.fasta</fastaFilePath></FastaFileInfo>
                <FastaFileInfo><fastaFilePath>/private/second.dat</fastaFilePath></FastaFileInfo>
              </fastaFiles>
              <filePaths><string>E:\\Private\\a.one.raw</string><string>/private/b.d</string></filePaths>
              <experiments><string/><string>run B</string></experiments>
              <fractions><short>32767</short><short>2</short></fractions>
              <ptms><boolean>False</boolean><boolean>true</boolean></ptms>
              <paramGroupIndices><int>0</int><int>1</int></paramGroupIndices>
              <referenceChannel><string></string><string>126</string></referenceChannel>
              <other><ibaq>False</ibaq></other>
              <parameterGroups>%s%s</parameterGroups>
            </MaxQuantParams>
            """.formatted(GROUP,GROUP.replace("Reporter ion MS2","TIMS MaxDIA")
                    .replace("<IsobaricLabelInfo/><IsobaricLabelInfo/>","")
                    .replace("<lfqMode>0","<lfqMode>1"));

    private MaxQuantDesign read(String xml) throws IOException {
        return MaxQuantDesign.read(Files.writeString(dir.resolve("mqpar.xml"),xml));
    }
    private void reject(String xml) {
        IOException ex=assertThrows(IOException.class,()->read(xml));
        assertFalse(ex.getMessage().toLowerCase(Locale.ROOT).contains("private"));
        assertFalse(ex.getMessage().contains(dir.toString()));
    }

    @Test void preservesVersionAndSourceSettingsAndOnlySummarizesBasenames() throws Exception {
        var d=read("\ufeff<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"+XML);
        assertEquals("1.6.14.0",d.version());
        assertEquals(4,d.threads());
        assertEquals(List.of("human database.fasta","second.dat"),d.fasta());
        assertEquals(Map.of("ibaq","True","matchBetweenRuns","False","quantMode","2","minPepLen","7",
                "peptideFdr","0.01","proteinFdr","1E-2","siteFdr","0.05"),d.settings());
        assertEquals(List.of(new MaxQuantDesign.Run("a.one.raw","a.one","",32767,0,false,""),
                new MaxQuantDesign.Run("b.d","b","run B",2,1,true,"126")),d.runs());
        assertEquals(new MaxQuantDesign.Group("Reporter ion MS2",0,2,1,2,"Trypsin/P;LysC",
                "Oxidation (M);Acetyl (Protein N-term)",""),d.groups().get(0));
        assertEquals("TIMS MaxDIA",d.groups().get(1).type());
        assertEquals(0,d.groups().get(1).channels());
        assertEquals(1,d.groups().get(1).lfq());
        assertTrue(d.document().getDocumentElement().getTextContent().contains("E:\\Private\\a.one.raw"));
        assertThrows(UnsupportedOperationException.class,()->d.runs().clear());
        assertThrows(UnsupportedOperationException.class,()->d.settings().clear());
    }

    @ParameterizedTest @ValueSource(strings={"1.6.17.0","2.0.1.0","2.2.0.0","2.4.7.0","2.5.1.0"})
    void optionalNormalizationIsPreserved(String version) throws Exception {
        var d=read(XML.replace("1.6.14.0",version).replace("</ibaq>","</ibaq><ibaqChargeNormalization>True</ibaqChargeNormalization>")
                .replace("TIMS MaxDIA","MaxDIA"));
        assertEquals(version,d.version());
        assertEquals("True",d.settings().get("ibaqChargeNormalization"));
        assertEquals("MaxDIA",d.groups().get(1).type());
    }

    @ParameterizedTest @ValueSource(strings={"<string>run B</string>","<short>2</short>","<int>1</int>",
            "<boolean>true</boolean>","<string>126</string>","<string>/private/b.d</string>"})
    void missingArraySlots(String field) {reject(XML.replace(field,""));}

    @ParameterizedTest @CsvSource(delimiter='|',value={
            "maxQuantVersion|unknown","numThreads|0","numThreads|-1","numThreads|4294967296",
            "quantMode|-1","quantMode|1.0","minPepLen|0","minPepLen|1e2","ibaq|yes","matchBetweenRuns|1",
            "peptideFdr|0","proteinFdr|1.0001","siteFdr|NaN","siteFdr|Infinity","siteFdr|-0.1","siteFdr|0x1p-1",
            "lfqMode|-1","lfqMinRatioCount|0","multiplicity|0","lcmsRunType|''","short|32768","short|0",
            "short|-1","int|2","int|-1","boolean|unknown"})
    void invalidFields(String key,String value) {
        reject(XML.replaceFirst("<"+key+">[^<]*</"+key+">","<"+key+">"+value+"</"+key+">"));
    }

    @ParameterizedTest @ValueSource(strings={"A.ONE.d","a.one.RAW","..","bad:name.raw","CON.raw","device*.d",
            "missingExtension","empty.","..raw","...d",".raw","b.raw&#10;line","bad|name.raw"})
    void ambiguousNames(String name) {reject(XML.replace("b.d",name));}

    @Test void malformedArraysAndMetadata() {
        reject(XML.replace("second.dat","HUMAN DATABASE.FASTA"));
        reject(XML.replace("<int>0</int>","<short>0</short>"));
        reject(XML.replace("<ptms>","<ptms>stray"));
        reject(XML.replace("run B","/private/experiment"));
        reject(XML.replace("<ibaq>True</ibaq>",""));
        reject(XML.replace("</ibaq>","</ibaq><ibaq>True</ibaq>"));
        reject(XML.replace("True","<string>True</string>"));
        reject(XML.replace("</ibaq>","</ibaq><ibaqChargeNormalization>invalid</ibaqChargeNormalization>"));
        reject(XML.replaceAll("(?s)<fastaFiles>.*?</fastaFiles>","<fastaFiles/>"));
        reject(XML.replaceAll("(?s)<parameterGroups>.*?</parameterGroups>","<parameterGroups/>"));
    }

    @Test void rejectUnsupportedXmlAndExternalReferences() {
        reject(XML.replace("MaxQuantParams","Other"));
        reject(XML.replace("xmlns:xsd","xmlns"));
        reject(XML.substring(0,XML.length()/2));
        reject("<!DOCTYPE MaxQuantParams [<!ENTITY path SYSTEM \"file:///private/a\">]>"+XML.replace("run B","&path;"));
        reject("<!DOCTYPE MaxQuantParams SYSTEM \"file:///private/schema.dtd\">"+XML);
        reject(XML.replace("run B","<xi:include xmlns:xi=\"http://www.w3.org/2001/XInclude\" href=\"file:///private/a\"/>"));
        reject(XML.replace("<other>","<other>"+"<nested>".repeat(70)).replace("</other>","</nested>".repeat(70)+"</other>"));
    }

    @Test void rejectOverlongDocument() {reject(XML+" ".repeat(8*1024*1024));}
}
