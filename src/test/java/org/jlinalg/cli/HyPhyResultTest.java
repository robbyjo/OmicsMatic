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

class HyPhyResultTest {
    @TempDir Path tmp;

    private static String classes(String key) {
        return """
            {"0":{"#":0.1,"proportion":0.5},"1":{"#":0.8,"proportion":0.4},"2":{"#":2,"proportion":0.1}}
            """.replace("#",key);
    }

    private static final String FIT="""
        {
          "analysis":{"version":"3.1","info":"BUSTED (test fixture)"},
          "input":{"number of sequences":3,"number of sites":8,"partition count":1},
          "tested":{"0":{"A":"test","B":"test","C":"test"}},
          "background":0,
          "fits":{
            "MG94xREV with separate rates for branch sets":{
              "Log Likelihood":-40,
              "Rate Distributions":{"non-synonymous/synonymous rate ratio for *test*":[[0.499999999999999999,1]]}
            },
            "Unconstrained model":{
              "Log Likelihood":-34,
              "Rate Distributions":{"Test":%s,"Synonymous site-to-site rates":%s}
            }
          },
          "test results":{"LRT":0,"p-value":0.5}
        }
        """.formatted(classes("omega"),classes("rate"));

    private Map<String,Long> read(String data,int codons) throws IOException {
        Path path=Files.writeString(tmp.resolve("fit.json"),data);
        return HyPhyResult.write(path,tmp,new ArrayList<>(),new HyPhyInput.Prepared(3,codons,1,2));
    }

    @Test void fullPrecisionRefitAndZeroTest() throws IOException {
        var totals=read(FIT,8);
        assertEquals(3L,totals.get("tested_branches"));
        assertEquals(1L,totals.get("ambiguous_codons"));
        assertEquals("3\t8\t0.499999999999999999\tyes\tyes\t0\t0.5",
                Files.readAllLines(tmp.resolve("estimate.tsv")).get(1));
    }

    @Test void savedPositiveTestIsSeparateFromTheFilter() throws IOException {
        String data=FIT.replace("0.499999999999999999","5e-1")
                .replace("\"LRT\":0,\"p-value\":0.5","\"LRT\":4,\"p-value\":0.06766764161830635")
                .replace("\"fits\":{","\"fits\":{\"Constrained model\":{\"Log Likelihood\":-36},");
        Path input=Files.writeString(tmp.resolve("fit.json"),data);
        Path dest=tmp.resolve("result");
        assertEquals(0,HyPhyCli.run(new String[]{"summarize","--json",input.toString(),"--out",dest.toString()}));
        assertEquals("3\t8\t0.5\tno\tyes\t4\t0.06766764161830635",
                Files.readAllLines(dest.resolve("estimate.tsv")).get(1));
    }

    @Test void rejectDimensionDrift() {
        assertThrows(IOException.class,()->read(FIT,7));
        assertFalse(Files.exists(tmp.resolve("estimate.tsv")));
    }

    @ParameterizedTest
    @ValueSource(strings={
        "BUSTED|RELAX","3.1|4.0","\"version\"|\"version\":\"3.1\",\"version\"",
        "0.499999999999999999|-1","0.499999999999999999|\"0.4\"","0.499999999999999999|1e900",
        ",1]]|,0.7]]",",1]]|,1],[0.1,1]]","*test*|*background*","\"C\":\"test\"|\"C\":\"background\"",
        "\"background\":0|\"background\":1","\"partition count\":1|\"partition count\":2",
        "\"number of sites\":8|\"number of sites\":0","\"p-value\":0.5|\"p-value\":1.5",
        "\"LRT\":0|\"LRT\":-1","\"LRT\":0|\"LRT\":1","\"p-value\":0.5|\"p-value\":0.01",
        "Unconstrained model|Constrained model","MG94xREV|initial","\"proportion\":0.4|\"proportion\":0.3",
        "Synonymous site-to-site rates|Background","\"2\":{|\"4\":{","\"omega\":2|\"omega\":null"
    })
    void incompatibleOrIncomplete(String edit) {
        String[] pair=edit.split("\\|",-1);
        String data=FIT.replace(pair[0],pair[1]);
        assertNotEquals(FIT,data);
        assertThrows(IOException.class,()->read(data,8));
        assertFalse(Files.exists(tmp.resolve("estimate.tsv")));
    }
}
