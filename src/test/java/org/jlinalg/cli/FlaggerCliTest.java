/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class FlaggerCliTest {
    @TempDir Path tmp;
    private static final int[] COUNTS = {
            288,706,929,972,1079,1413,1942,2505,2940,3209,3425,3775,4379,5201,6058,6704,
            6937,6667,5940,4908,3772,2715,1862,1263,907,747,725,788,892,1004,1102,1168,
            1195,1177,1119,1028,915,792,673,566,479,413,369,344,332,330,331,332,330,322,
            308,287,262,233,202,170,140,112,88,67,49
    };
    private static final String PEOPLE = "subject\tcohort\na\tgroup1\nb\tgroup2\nc\tgroup1\n";
    private static final String EXCLUDED = "subject\texcluded\n";

    private static String histogram() {
        var table = new StringBuilder();
        for (int i=0;i<COUNTS.length;i++) table.append(i).append('\t').append(COUNTS[i]).append('\n');
        return table.toString();
    }

    private String file(String name) throws Exception {
        return Files.readString(tmp.resolve("result").resolve(name)).replace("\r\n","\n");
    }

    private Map<String,String> invoke(int code,String sub,String data,String excluded,String... flags)
            throws Exception {
        Path input = tmp.resolve("input.tsv.gz"), result = tmp.resolve("result"), ex = tmp.resolve("ex.tsv");
        if (data!=null) {
            try (var stream = new GZIPOutputStream(Files.newOutputStream(input))) {
                stream.write(data.getBytes(java.nio.charset.StandardCharsets.UTF_8));
            }
        }
        if (excluded!=null) Files.writeString(ex,excluded);
        var args = new ArrayList<>(List.of(sub,"--input",input.toString(),"--out",result.toString()));
        if (sub.equals("cohort")) args.addAll(List.of("--excluded",ex.toString()));
        args.addAll(List.of(flags));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(code,FlaggerCli.run(args.toArray(String[]::new),log,log),bytes.toString());
        }
        assertTrue(Files.exists(result.resolve("manifest.yaml")));
        assertTrue(Files.exists(result.resolve("analysis-status.json")));
        if (code!=0) {
            String msg = code==3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString().contains(msg));
            assertTrue(file("WARNINGS.md").contains(msg));
            for (String name : List.of("summary","probabilities","components","cohorts","exclusions"))
                assertFalse(Files.exists(result.resolve(name+".tsv")));
            return Map.of();
        }
        var values = new HashMap<String,String>();
        file("summary.tsv").lines().skip(1).forEach(s->{
            var fields=s.split("\t");
            values.put(fields[0],fields[1]);
        });
        return values;
    }

    @Test void constrainedMixture() throws Exception {
        var r=invoke(0,"fit",histogram(),null,"--start","16");
        assertEquals("61",r.get("bins"));
        assertEquals("99887",r.get("observations"));
        assertEquals("true",r.get("converged"));
        assertEquals("29",r.get("iterations"));
        assertEquals(15.976127457827454,Double.parseDouble(r.get("mean")),1e-10);
        assertEquals(12.63825249040085,Double.parseDouble(r.get("variance")),1e-10);
        assertEquals(2.4009715718099347,Double.parseDouble(r.get("poisson_rate")),1e-10);
        assertEquals(.9999938888622952,Double.parseDouble(r.get("weight_sum")),1e-12);
        assertTrue(file("components.tsv").contains("-1\tduplicated\t"));
        assertEquals(62,file("probabilities.tsv").lines().count());
        String[] nine=file("probabilities.tsv").lines().toList().get(10).split("\t");
        assertEquals(3184.8631197147424,Double.parseDouble(nine[2]),1e-8);
        assertEquals(.000622989468015578,Double.parseDouble(nine[3]),1e-12);
        assertEquals(.6827645757975945,Double.parseDouble(nine[4]),1e-12);
        assertEquals(.3166013346598175,Double.parseDouble(nine[5]),1e-12);
        assertEquals(.000011100074572389929,Double.parseDouble(nine[6]),1e-12);
    }

    @Test void inferredStartIsLastBinAboveCutoff() throws Exception {
        var result=invoke(0,"fit","coverage\tfrequency\n"+histogram(),null);
        assertEquals("18.0",result.get("initial_mean"));
        assertEquals("16",result.get("scale_bin"));
        var rows=file("probabilities.tsv").lines().skip(1).toList();
        for (int i=0;i<COUNTS.length;i++) {
            var fields=rows.get(i).split("\t");
            assertEquals(i,Integer.parseInt(fields[0]));
            assertEquals(COUNTS[i],Integer.parseInt(fields[1]));
            assertEquals(1.0,Arrays.stream(fields).skip(3).mapToDouble(Double::parseDouble).sum(),1e-14);
            if (i==16) assertEquals(COUNTS[i],Double.parseDouble(fields[2]),1e-10);
        }
    }

    @Test void zeroMassRetainsZeroTableAndWarning() throws Exception {
        var result=invoke(0,"fit","0 0\n1 0\n2 0\n",null);
        assertEquals("NA",result.get("converged"));
        assertTrue(file("probabilities.tsv").endsWith("2\t0\t0\t0\t0\t0\t0\n"));
        assertTrue(file("WARNINGS.md").contains("All frequencies are zero"));
        assertFalse(Files.exists(tmp.resolve("result/components.tsv")));
    }

    @Test void missingHistogram() throws Exception { invoke(3,"fit",null,null); }

    @ParameterizedTest @ValueSource(strings={
            "0\t2\n2\t1\n","1\t2\n","0 2\n0 3\n","0 -1\n","coverage frequency\n",
            "0\t1.5\n","0 9223372036854775808\n","0 9007199254740992\n","0 5\n1 4\n2 3\n",
            "0 1 2\n","0 1\n1 1\n2 x\n"})
    void invalidHistogram(String invalid) throws Exception { invoke(2,"fit",invalid,null); }

    @ParameterizedTest @ValueSource(strings={"0","-1","1e-40","NaN","Infinity","1000000000"})
    void invalidStart(String seed) throws Exception {
        invoke(2,"fit",histogram(),null,"--start",seed);
    }

    @Test void zeroVariance() throws Exception {
        invoke(2,"fit","0 0\n1 0\n2 2\n",null,"--start","2");
    }

    @Test void exactCohortAccounting() throws Exception {
        var q=invoke(0,"cohort",PEOPLE,EXCLUDED+"b\t1\nc\t2\n");
        assertEquals("6",q.get("observations"));
        assertEquals("3",q.get("reported_remaining"));
        assertEquals("3",q.get("verified_remaining"));
        assertEquals("0.5",q.get("reported_fraction"));
        assertTrue(file("cohorts.tsv").contains("group1\t2\t4"));
    }

    @Test void noExclusions() throws Exception {
        var q=invoke(0,"cohort",PEOPLE,EXCLUDED);
        assertEquals("6",q.get("verified_remaining"));
    }

    @Test void unmatchedKeyStaysUnresolved() throws Exception {
        var q=invoke(0,"cohort",PEOPLE,EXCLUDED+"b\t1\nC\t1\n");
        assertEquals("4",q.get("reported_remaining"));
        assertEquals("1",q.get("unmatched_exclusions"));
        assertEquals("NA",q.get("verified_remaining"));
        assertTrue(file("exclusions.tsv").contains("C\t1\tfalse"));
        assertTrue(file("WARNINGS.md").contains("Unmatched exclusions"));
    }

    @Test void missingExclusions() throws Exception { invoke(3,"cohort",PEOPLE,null); }
    @Test void duplicatePerson() throws Exception { invoke(2,"cohort",PEOPLE+"b\tother\n",EXCLUDED); }

    @ParameterizedTest @ValueSource(strings={"a\t0\n","a\t3\n","b\t1\nb\t2\n","NA\t1\n",
            "a\t1\t2\n","b\t-1\n","b\t2\nc\t2\nd\t2\ne\t1\n"})
    void inconsistentExclusions(String row) throws Exception { invoke(2,"cohort",PEOPLE,EXCLUDED+row); }
}
