/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.atomic.AtomicInteger;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class OncoScoreQueryCliTest {
    @TempDir Path root;
    private byte[] bytes(String text) { return text.getBytes(StandardCharsets.UTF_8); }
    private byte[] hits(long n) {
        return bytes("<eSearchResult><Count>"+n+"</Count><IdList><Id>17</Id></IdList>"
                +"<TranslationStack><TermSet><Count>99999</Count></TermSet></TranslationStack>"
                +"<QueryTranslation>translated term</QueryTranslation></eSearchResult>");
    }

    private int run(String dest, OncoScorePubmed.Source source, String... extra) throws Exception {
        var args=new ArrayList<>(List.of("query","--genes",root.resolve("genes").toString(),
                "--out",root.resolve(dest).toString()));
        args.addAll(List.of(extra));
        try (var log=new PrintStream(new ByteArrayOutputStream())) {
            return OncoScoreQueryCli.run(args.toArray(String[]::new),log,log,source);
        }
    }

    @Test void usesOnlyTopLevelCountAndHandlesMissingPhrasesAsOriginal() throws Exception {
        assertEquals(17623,OncoScorePubmed.parse(hits(17623)).reportedCount());
        String s="<eSearchResult><Count>0</Count><IdList/><ErrorList><PhraseNotFound>unknown</PhraseNotFound></ErrorList></eSearchResult>";
        assertEquals(-1,OncoScorePubmed.parse(bytes(s)).scoreCount());
        assertEquals(0,OncoScorePubmed.parse(bytes(s.replace("<IdList/>","<IdList></IdList>"))).scoreCount());
        assertThrows(IOException.class,()->OncoScorePubmed.parse(bytes("<eSearchResult><ERROR>busy</ERROR></eSearchResult>")));
        assertThrows(IOException.class,()->OncoScorePubmed.parse(bytes("<eSearchResult><TranslationStack><Count>9</Count></TranslationStack></eSearchResult>")));
    }

    @Test void realDtdIsIgnoredAndTemplatesMatchRelease() throws Exception {
        String xml="<!DOCTYPE eSearchResult SYSTEM 'file:///must-not-be-opened'>"+new String(hits(24),StandardCharsets.UTF_8);
        assertEquals(24,OncoScorePubmed.parse(bytes(xml)).scoreCount());
        assertEquals("a681a52c7038ddad2a69576e696316edaee57dff6d962767005386830ddb3bee",
                OncoScorePubmed.key(OncoScorePubmed.template(false)+"\n"));
        assertEquals("68685b3637b75ca5e2bbe3ac44ae704e3cd8e4b04996557d14daa60fe4f85134",
                OncoScorePubmed.key(OncoScorePubmed.template(true)+"\n"));
        assertEquals("MYC[All Fields](0001/01/01[PDAT] : 2024/09/16[PDAT])",
                OncoScorePubmed.term("MYC","2024/09/16",false,null,""));
    }

    @Test void integrityCheckedReplayMakesNoNetworkRequests() throws Exception {
        Files.writeString(root.resolve("genes"),"MYC\nMYC\nSMAD7\n");
        assertEquals(0,run("first",term->hits(term.contains("lymphoma")?9:20)));
        OncoScorePubmed.Source noNetwork = term->{throw new AssertionError("Unexpected network call");};
        assertEquals(0,run("second",noNetwork,"--reuse",root.resolve("first").toString(),"--offline","true"));
        for (String name:List.of("counts.tsv","queries.tsv","responses.tsv"))
            assertArrayEquals(Files.readAllBytes(root.resolve("first/"+name)),Files.readAllBytes(root.resolve("second/"+name)));
        assertEquals(List.of("gene\tCitationsGene\tCitationsGeneInCancer","MYC\t20\t9","SMAD7\t20\t9"),
                Files.readAllLines(root.resolve("second/counts.tsv")));
        Path raw=root.resolve("first/responses/"+OncoScorePubmed.key("MYC[All Fields]")+".xml");
        Files.writeString(raw,"corrupt");
        assertEquals(2,run("broken",noNetwork,"--reuse",root.resolve("first").toString(),"--offline","true"));
        assertFalse(Files.exists(root.resolve("broken/counts.tsv")));
        assertTrue(Files.readString(root.resolve("broken/WARNINGS.md")).contains("checksum"));
    }

    @Test void preservesPartialResponsesAndResumesOnlyWhatIsMissing() throws Exception {
        Files.writeString(root.resolve("genes"),"A1CF\nMYC\n");
        var calls = new AtomicInteger();
        assertEquals(3,run("partial",term->{if(calls.incrementAndGet()>1)throw new IOException("outage");return hits(17);}));
        assertEquals(2,calls.get());
        assertEquals(List.of("gene\tCitationsGene\tCitationsGeneInCancer","A1CF\t17\tNA","MYC\tNA\tNA"),
                Files.readAllLines(root.resolve("partial/counts.tsv")));
        assertTrue(Files.readString(root.resolve("partial/WARNINGS.md")).contains("SKIP3"));
        var recovered=new AtomicInteger();
        assertEquals(0,run("resumed",term->{recovered.incrementAndGet();return hits(4);},"--reuse",root.resolve("partial").toString()));
        assertEquals(3,recovered.get());
    }

    @Test void datesCustomSuffixDeduplicationAndLimits() throws Exception {
        Files.writeString(root.resolve("genes"),"SMAD7\n");
        Path dates=root.resolve("dates");Files.writeString(dates,"2024/09/16\n2024/09/16\n");
        var seen=new ArrayList<String>();
        assertEquals(0,run("dated",term->{seen.add(term);return hits(13);},"--dates",dates.toString(),"--custom-search","[All Fields] AND CRC AND "));
        assertEquals(List.of("SMAD7[All Fields](0001/01/01[PDAT] : 2024/09/16[PDAT])",
                "SMAD7[All Fields] AND CRC AND (0001/01/01[PDAT] : 2024/09/16[PDAT])"),seen);
        assertEquals("2024/09/16\tSMAD7\t13\t13",Files.readAllLines(root.resolve("dated/counts.tsv")).get(1));
        Files.writeString(dates,"2024/02/30\n");
        assertEquals(2,run("bad-date",term->hits(0),"--dates",dates.toString()));
        assertEquals(2,run("limit",term->hits(0),"--gene-limit","0"));
    }
}
