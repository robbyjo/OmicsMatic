/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class SraPathCliTest {
    @TempDir Path dir;
    private static final String URL = "https://sra-pub-src-1.s3.amazonaws.com/SRR123456/test.bam.1";
    private static final String ITEM = """
            <SRAFile filename="test.bam" version="1" md5="0123456789abcdef0123456789abcdef"
              size="6573000000" supertype="Original" semantic_name="10X Genomics bam file" url="@">
              <Alternatives access_type="anonymous" url="@"/>
            </SRAFile>
            """.replace("@",URL);
    private static final String RUN = """
            <RUN accession="SRR123456"><EXPERIMENT_REF accession="SRX123456"/>
            <SRAFiles>@</SRAFiles></RUN>
            """.replace("@",ITEM);
    private static String xml(String runs) {
        return """
                <EXPERIMENT_PACKAGE_SET><EXPERIMENT_PACKAGE>
                <EXPERIMENT accession="SRX123456"/><SAMPLE><SAMPLE_NAME>
                <TAXON_ID>9606</TAXON_ID></SAMPLE_NAME></SAMPLE>
                <RUN_SET>@</RUN_SET></EXPERIMENT_PACKAGE></EXPERIMENT_PACKAGE_SET>
                """.replace("@",runs);
    }
    private void execute(String xml, int want, String... options) throws Exception {
        Path input=dir.resolve("in.xml"), out=dir.resolve("out");
        if (xml != null) Files.writeString(input,xml);
        var args = new ArrayList<>(List.of("locate","--input",input.toString(),"--out",out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(want,SraPathCli.run(args.toArray(String[]::new),stream,stream),log.toString());
        }
        assertEquals(want==0,Files.exists(out.resolve("locations.tsv")));
        assertEquals(want==0,Files.exists(out.resolve("runs.tsv")));
        if (want!=0) {
            String code = want==3?"SKIP3":"FAIL2";
            assertTrue(log.toString().contains(code));
            assertTrue(read("WARNINGS.md").contains(code));
        }
    }
    private String read(String name) throws Exception {
        return Files.readString(dir.resolve("out").resolve(name)).replace("\r\n","\n");
    }

    @Test void recordsAllVersionsAndLargeSize() throws Exception {
        var extra=ITEM.replace("version=\"1\"","version=\"2\"").replace(".bam.1",".bam.2");
        execute(xml(RUN.replace(ITEM,ITEM+extra)),0);
        var rows=read("locations.tsv").lines().toList();
        assertEquals(3,rows.size());
        assertTrue(rows.get(1).contains("6573000000"));
        assertTrue(rows.get(1).endsWith(URL));
        assertTrue(rows.get(2).endsWith("test.bam.2"));
    }
    @Test void suppliedOrderAndPartialSuccess() throws Exception {
        execute(xml(RUN+RUN.replace("SRR123456","SRR654321")),0,
                "--runs","SRR654321,SRR999999,SRR123456");
        var lines=read("runs.tsv").lines().toList();
        assertTrue(lines.get(1).startsWith("SRR654321"));
        assertTrue(lines.get(2).contains("run-absent"));
        assertTrue(lines.get(3).startsWith("SRR123456"));
        assertTrue(read("WARNINGS.md").contains("SRR999999"));
        assertTrue(read("analysis-status.json").contains("completed-with-warnings"));
    }
    @Test void noInput() throws Exception { execute(null,3); }
    @Test void repeatedVersion() throws Exception { execute(xml(RUN.replace(ITEM,ITEM+ITEM)),2); }
    @Test void repeatedRun() throws Exception { execute(xml(RUN+RUN),2); }
    @Test void noLocation() throws Exception { execute(xml(RUN.replace(ITEM,"")),3); }
    @Test void noRequestedMatch() throws Exception { execute(xml(RUN),3,"--runs","SRR999999"); }
    @Test void mismatchedExperiment() throws Exception {
        execute(xml(RUN.replace("SRX123456","SRX123457")),2);
    }
    @Test void partiallyListedRun() throws Exception {
        var blocked = ITEM.replace("test.bam","other.bam").replace("anonymous","private");
        execute(xml(RUN.replace(ITEM,ITEM+blocked)),0);
        assertTrue(read("runs.tsv").contains("partial\t2\t1"));
        assertFalse(read("locations.tsv").contains("other.bam"));
    }
    @ParameterizedTest @ValueSource(strings={"9606","6573000000","0123456789abcdef","test.bam","SRR123456"})
    void malformedFields(String field) throws Exception { execute(xml(RUN).replace(field,"?"),2); }
    @ParameterizedTest @ValueSource(strings={"foo","SRR123456,SRR123456","SRR123456,","SRX123456"})
    void malformedRunList(String s) throws Exception { execute(xml(RUN),2,"--runs",s); }
    @ParameterizedTest @ValueSource(strings={"anonymous","10X Genomics bam file","Original"})
    void requiresVerifiedLabels(String key) throws Exception { execute(xml(RUN.replace(key,"unknown")),3); }
    @ParameterizedTest @ValueSource(strings={"?temporary=example","#section","/other"})
    void privateLocationsOmitted(String suffix) throws Exception {
        execute(xml(RUN.replace(URL,URL+suffix)),3);
        assertFalse(read("WARNINGS.md").contains(suffix));
    }
}
