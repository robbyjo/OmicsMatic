/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Set;
import java.util.stream.Collectors;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class OmicsCatalogFamiliesTest {
    @TempDir Path tmp;

    private Path search(String name, String... options) throws Exception {
        Path dir = tmp.resolve(name);
        var args = new ArrayList<>(List.of("search","--out",dir.toString()));
        args.addAll(List.of(options));
        var buffer = new ByteArrayOutputStream();
        try (var out = new PrintStream(buffer, true, StandardCharsets.UTF_8)) {
            assertEquals(0, OmicsCatalogCli.run(args.toArray(String[]::new),out,out),buffer::toString);
        }
        return dir;
    }

    private static List<String> table(Path dir, String name) throws Exception {
        return Files.readAllLines(dir.resolve(name+".tsv"));
    }

    @Test void aliasesRetainExactIdsAndObservationNumbers() throws Exception {
        Path dir = search("all","--status","validated-family-alias");
        var rows = table(dir,"families");
        var uses = table(dir,"observations");
        assertEquals(86,rows.size());
        assertEquals(uses.size(),rows.size());
        assertEquals(24,table(dir,"tools").size());
        assertEquals(1,table(dir,"skipped").size());
        for (int i = 1; i < rows.size(); ++i) {
            String[] f = rows.get(i).split("\t",-1);
            assertEquals(8,f.length);
            assertTrue(uses.get(i).startsWith(f[0]+"\t"+f[1]+"\t"+f[2]+"\t"));
            assertFalse(f[4].isBlank() || f[5].isBlank());
            assertTrue(f[6].startsWith("docs/") && f[7].endsWith(".java"));
        }
        assertEquals(18,rows.stream().skip(1).map(r -> r.split("\t")[3]).distinct().count());
    }

    @ParameterizedTest @ValueSource(strings={"gcta","COJO","FastGwa","review-gcta-greml","review-fastgwa-glmm"})
    void sharedSearchIncludesThePrimaryAndRelatedLabels(String key) throws Exception {
        Path dir = search("gcta","--family",key);
        assertEquals(Set.of("gcta","cojo","fastgwa","review-gcta-greml","review-fastgwa-glmm"),
                table(dir,"tools").stream().skip(1).map(r -> r.split("\t")[0]).collect(Collectors.toSet()));
        assertEquals(36,table(dir,"observations").size());
        assertEquals(16,table(dir,"families").size());
    }

    @Test void exactLabelAndOtherFiltersRemainIntersections() throws Exception {
        Path narrow = search("one","--family","cojo","--id","fastgwa");
        assertEquals(table(search("exact","--id","fastgwa"),"observations"),table(narrow,"observations"));
        Path none = search("empty","--family","gcta","--id","voom");
        assertEquals(1,table(none,"families").size());
        assertTrue(Files.readString(none.resolve("WARNINGS.md")).contains("No matches"));
    }

    @Test void correlationMatrixAndRegressionUseSeparateRoutes() throws Exception {
        Path dir = search("bgen","--family","ldstore","--paper","R010","--status","validated-family-alias");
        var rows = table(dir,"families");
        assertEquals(2,rows.size());
        assertTrue(rows.get(1).contains("\treview-ldscore\tldstore\tldstore-tools from-bgen"));
        assertTrue(rows.get(1).contains("LDstore 2.0"));
        assertEquals(1,table(search("rg","--family","ldsc","--id","review-ldscore"),"observations").size());
    }

    @Test void standaloneAndExcludedIdsStillRespectStatus() throws Exception {
        Path excluded = search("excluded","--family","cellranger");
        assertEquals(2,table(excluded,"skipped").size());
        assertEquals(1,table(excluded,"families").size());
        assertTrue(Files.readString(excluded.resolve("WARNINGS.md")).contains("Skip"));
        Path solo = search("plink","--family","plink");
        assertEquals(71,table(solo,"observations").size());
        assertEquals(1,table(solo,"families").size());
    }
}
