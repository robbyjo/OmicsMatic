/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MixedCountsDesignTest {
    @TempDir Path tmp;
    private static final String DATA = "A\tbatch\tid\tz\tB\ty\tdistrict\tlog_N\textra\n"
            + "case one\tnorth lab\t001\t1\t0\t3\touter west\t-1.5\tNA\n"
            + "case two\tnorth lab\t002\t4\t1\t0\tinner east\t0\tNA\n"
            + "case one\tsouth lab\t003\t3\t0\t10\tinner east\t2.4\tNA\n"
            + "case two\tsouth lab\t004\t2\t1\t4\touter west\t0.25\tNA\n";

    private static Map<String,String> options(String... pairs) {
        var opts = new HashMap<>(Map.of("family","nbinom2","response","y","terms","B,z"));
        for (int i = 0; i < pairs.length; i += 2) opts.put(pairs[i],pairs[i+1]);
        return opts;
    }

    private Map<String,Object> prepare(String data, Map<String,String> opts) throws IOException {
        Path in = Files.writeString(tmp.resolve("observations.tsv"), data);
        return MixedCountsDesign.prepare(in, tmp.resolve("selected.tsv"), opts);
    }

    private void reject(String data, Map<String,String> opts) {
        assertThrows(IOException.class, () -> prepare(data, opts), opts::toString);
        assertFalse(Files.exists(tmp.resolve("selected.tsv")));
    }

    @Test void orderMetadataAndLabelsArePreserved() throws Exception {
        var opts = options("terms","A:B,B,z,A", "factors","A", "test","B:A",
                "random","district,batch", "offset","log_N", "out","unrelated");
        var meta = prepare(DATA,opts);
        assertInstanceOf(LinkedHashMap.class,meta);
        assertEquals(List.of("family","response","terms","test","factors","random","numeric","offset","rows"),
                List.copyOf(meta.keySet()));
        assertEquals("nbinom2",meta.get("family"));
        assertEquals("y",meta.get("response"));
        assertEquals(List.of("A:B","B","z","A"),meta.get("terms"));
        assertEquals(List.of("A:B"),meta.get("test"));
        assertEquals(List.of("A"),meta.get("factors"));
        assertEquals(List.of("district","batch"),meta.get("random"));
        assertEquals(List.of("B","z"),meta.get("numeric"));
        assertEquals("log_N",meta.get("offset"));
        assertEquals(4,meta.get("rows"));
        try (var parser = AnalysisFileSupport.open(tmp.resolve("selected.tsv"))) {
            assertEquals(List.of("id","y","A","B","z","district","batch","log_N"),parser.getHeaderNames());
            var rows = parser.stream().map(r -> r.toList()).toList();
            assertEquals(4,rows.size());
            assertEquals(List.of("001","3","case one","0","1","outer west","north lab","-1.5"),rows.get(0));
            assertEquals(List.of("004","4","case two","1","2","outer west","south lab","0.25"),rows.get(3));
        }
    }

    @Test void optionalComponentsHaveStableTypesAndCountsMayBeZero() throws Exception {
        for (String family : List.of("compois","nbinom1","nbinom2")) {
            var meta = prepare(DATA,options("family",family));
            assertEquals(family,meta.get("family"));
            for (String key : List.of("test","factors","random")) assertEquals(List.of(),meta.get(key));
            assertEquals("",meta.get("offset"));
            assertEquals(List.of("B","z"),meta.get("numeric"));
            assertEquals("id\ty\tB\tz",Files.readAllLines(tmp.resolve("selected.tsv")).get(0));
        }
    }

    @Test void threeWayModelCanDropAllTermsOrAnEntireBranch() throws Exception {
        String model = "A,B,z,A:B,A:z,B:z,A:B:z";
        var opts = options("terms",model, "factors","A", "test",model);
        assertEquals(List.of(model.split(",")),prepare(DATA,opts).get("test"));
        opts.put("test","A,A:B,A:z,A:B:z");
        assertEquals(List.of("A","A:B","A:z","A:B:z"),prepare(DATA,opts).get("test"));
    }

    @Test void doublesQuotedLabelsForTheRTableReader() throws Exception {
        String data = DATA.replace("case one","\"case \"\"blue\"\" one\"").replace("case two","case #2");
        prepare(data, options("terms","A","factors","A"));
        Path output = tmp.resolve("selected.tsv");
        assertTrue(Files.readString(output).contains("\t\"case \"\"blue\"\" one\""));
        try (var parser = AnalysisFileSupport.open(output)) {
            var rows = parser.stream().map(r -> r.toList()).toList();
            assertEquals(List.of("001","3","case \"blue\" one"),rows.get(0));
            assertEquals(List.of("002","0","case #2"),rows.get(1));
        }
    }

    @Test void betaAcceptsOnlyInteriorValues() throws Exception {
        var opts = options("family","beta","terms","B");
        String base = "id\ty\tB\n1\t0.2\t4\n2\t";
        for (String value : List.of("0","1","-0.1","1.1","NaN","Infinity","NA","1e-500"))
            reject(base + value + "\t3\n", opts);
        assertEquals(2,prepare(base + "0.75\t3\n",opts).get("rows"));
    }

    @Test void rejectCountsThatWouldRoundToIntegers() {
        for (String value : List.of("-1","1.25","0.9999999999999999999","1e-999","9007199254740993","1d","Inf","NaN"))
            reject("id\ty\tz\none\t" + value + "\t2\n", options("terms","z"));
    }

    @Test void rejectMissingAndUnknownSettings() {
        for (String key : List.of("family","response","terms")) {
            var opts = options();
            opts.remove(key);
            reject(DATA,opts);
        }
        reject(DATA,options("family","poisson"));
        for (String key : List.of("terms","response","random","offset","test","factors"))
            reject(DATA,options(key,"absent"));
    }

    @Test void rejectExpressionsReservedNamesAndAmbiguousRoles() {
        for (String name : List.of("NA","NA_real_","TRUE","if","function","1B","b.1","z+1","log(z)","x|id",
                "β","_var","b c","A*B","A::B")) {
            String input = "id\ty\t" + name + "\n1\t2\t0\n2\t3\t1\n";
            reject(input, options("terms",name));
        }
        for (var opts : List.of(options("response","id"),options("response","B"),options("terms","id"),
                options("random","B"),options("random","batch,batch"),options("factors","B,B"),
                options("offset","z"),options("offset","id"),options("offset","y"),
                options("offset","batch","random","batch"),options("offset","log_N,z")))
            reject(DATA,opts);
    }

    @Test void rejectInconsistentTermsAndInvalidNestedModels() {
        for (String bad : List.of("B,B","B,","B,,z","B,B:B","B:z,z","B,z,z:B,B:z","B,z,A,B:z:A:B"))
            reject(DATA, options("terms",bad));
        for (String bad : List.of("B","A:B","A:B:z,A:B:z","A:B,B:A","A:z:B,A,z:z","other","B:z:A,B"))
            reject(DATA,options("terms","A,B,z,A:B,A:z,B:z,A:B:z","factors","A","test",bad));
    }

    @Test void checkEachGroupingColumnAndEverySelectedValue() {
        var opts = options("terms","A,z","factors","A","random","district,batch","offset","log_N");
        reject(DATA.replace("south lab","north lab"),opts);
        reject(DATA.replace("north lab\t002","east lab\t002").replace("south lab\t004","west lab\t004"),opts);
        reject(DATA.replace("inner east","outer west"),opts);
        reject(DATA.replace("case one","NA"),opts);
        reject(DATA.replace("case one","\"case\tone\""),opts);
        reject(DATA.replace("north lab"," "),opts);
        reject(DATA.replace("-1.5","Inf"),opts);
        reject(DATA.replace("004\t2","004\tbad"),opts);
        reject(DATA.replace("004","001"),opts);
        reject(DATA.replace("003","NA"),opts);
        reject(DATA.replace("0.25\tNA","0.25"),opts);
        reject(DATA.substring(0, DATA.indexOf('\n')+1),opts);
    }

    @Test void failedValidationPreservesOriginalAndExistingDestination() throws Exception {
        Path dest = Files.writeString(tmp.resolve("selected.tsv"),"prior result\n");
        Path input = Files.writeString(tmp.resolve("observations.tsv"),DATA);
        assertThrows(IOException.class, () -> MixedCountsDesign.prepare(input,dest,options("random","district","offset","A")));
        assertEquals("prior result\n",Files.readString(dest));
        assertThrows(IOException.class, () -> MixedCountsDesign.prepare(input,input,options()));
        assertEquals(DATA,Files.readString(input));
    }
}
