/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ColocSignalsCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream errors=new ByteArrayOutputStream();
    private String traits="trait\ttype\tn\tsdY\ts\tstats\tld\n"+
            "A\tquant\t1000\t1\tNA\tA.tsv\tNA\nB\tcc\t2000\tNA\t0.4\tB.tsv\tNA\n";
    private final String jobs="comparison\tgroup\ttrait1\ttrait2\nAB\tProtein\tA\tB\n";
    private Map<String,String> args() {
        return new LinkedHashMap<>(Map.of("--method","abf","--traits",dir.resolve("traits").toString(),
                "--pairs",dir.resolve("pairs").toString(),"--out",dir.resolve("new").toString(),
                "--rscript",dir.resolve("unavailable").toString()));
    }
    private void manifests() throws IOException {
        Files.writeString(dir.resolve("traits"),traits);
        Files.writeString(dir.resolve("pairs"),jobs);
    }
    private int run(Map<String,String> options) {
        List<String> flags=new ArrayList<>();
        options.forEach((k,v)-> {flags.add(k); flags.add(v);});
        return ColocSignalsCli.run(flags.toArray(String[]::new),new PrintStream(OutputStream.nullOutputStream()),
                                  new PrintStream(errors));
    }
    @Test void help() {
        assertEquals(0,ColocSignalsCli.run(new String[]{"--help"},new PrintStream(errors),System.err));
        assertTrue(errors.toString().contains("--odds"));
    }
    @Test void sharedPriorIsMethodSpecific() {
        var args=args();
        assertEquals(1e-5,ColocSignalsCli.Options.parse(args).p12());
        args.put("--method","susie");
        assertEquals(5e-6,ColocSignalsCli.Options.parse(args).p12());
        args.put("--p12","1e-6");
        assertEquals(1e-6,ColocSignalsCli.Options.parse(args).p12());
    }
    @Test void invalidOptions() {
        Map.of("--overlap","1","--p12","0.1","--purity","0","--timeout","0","--h4","1.1",
               "--coverage","1","--odds","-1","--p1","NaN","--effects","2","--p2","Infinity").forEach((k,v)->{
            var args=args();
            args.put(k,v);
            assertThrows(IllegalArgumentException.class,()->ColocSignalsCli.Options.parse(args),k);
        });
    }
    @Test void missingPlan() throws IOException {
        assertEquals(3,run(args()));
        assertTrue(Files.readString(dir.resolve("new/WARNINGS.md")).contains("Restore"));
    }
    @Test void missingStatistics() throws IOException {
        manifests();
        assertEquals(3,run(args()));
        String status=Files.readString(dir.resolve("new/comparisons.tsv"));
        assertTrue(status.contains("SKIP3") && status.contains("A.tsv") && status.contains("B.tsv"));
        assertEquals(1,Files.readAllLines(dir.resolve("new/maxima.tsv")).size());
        assertFalse(Files.exists(dir.resolve("new/R.log")));
    }
    @Test void missingRuntime() throws IOException {
        manifests();
        for(String id:List.of("A","B")) Files.writeString(dir.resolve(id+".tsv"),"SNP\tbeta\tvarbeta\n");
        assertEquals(3,run(args()));
        assertTrue(errors.toString().contains("R_LIBS_USER"));
        assertFalse(Files.exists(dir.resolve("new/signals.tsv")));
    }
    @Test void badGzipOverridesSkip() throws IOException {
        traits=traits.replace("B.tsv","B.tsv.gz");
        manifests();
        Files.writeString(dir.resolve("B.tsv.gz"),"not gzip");
        assertEquals(2,run(args()));
        assertTrue(Files.readString(dir.resolve("new/comparisons.tsv")).contains("FAIL2"));
    }
    @Test void preserveDestination() throws IOException {
        Files.createDirectory(dir.resolve("new"));
        Path md=dir.resolve("new/WARNINGS.md");
        Files.writeString(md,"retained");
        assertEquals(2,run(args()));
        assertEquals("retained",Files.readString(md));
    }

    private int ingest(String h,String post) throws Exception {
        manifests();
        var request=ColocSignalPlan.read(dir.resolve("traits"),dir.resolve("pairs"),"abf");
        Files.writeString(dir.resolve("status.tsv"),"comparison\tstatus\tdetail\nAB\tOK\t-\n");
        Files.writeString(dir.resolve("post.tsv"),"comparison\tsignal1\tsignal2\tnsnps\th0\th1\th2\th3\th4\nAB\t0\t0\t2\t"+h+"\n");
        Files.writeString(dir.resolve("snps.tsv"),"comparison\tsignal1\tsignal2\tSNP\tposterior\n"+post);
        return ColocSignalResults.publish(request,Map.of(),ColocSignalsCli.Options.parse(args()),dir,
                Files.createDirectory(dir.resolve("new")),System.out,new PrintStream(errors));
    }
    @Test void rejectUnnormalizedHypotheses() throws Exception {
        assertEquals(2,ingest("0\t0\t0\t1\t1","AB\t0\t0\ta\t0.5\nAB\t0\t0\tb\t0.5\n"));
        assertEquals(1,Files.readAllLines(dir.resolve("new/signals.tsv")).size());
    }
    @Test void rejectUnnormalizedConditionalMass() throws Exception {
        assertEquals(2,ingest("0\t0\t0\t0.1\t0.9","AB\t0\t0\ta\t1\nAB\t0\t0\tb\t1\n"));
        assertEquals(1,Files.readAllLines(dir.resolve("new/snps.tsv")).size());
        assertEquals(1,Files.readAllLines(dir.resolve("new/maxima.tsv")).size());
    }
    @Test void misorderedSignalRejectsOutput() {
        assertThrows(IOException.class,()->ingest("0\t0\t0\t0.1\t0.9","AB\t0\t0\ta\t0.5\nAB\t1\t0\tb\t0.5\n"));
    }
    @Test void belowThresholdStillReportsMaximum() throws Exception {
        assertEquals(0,ingest("0\t0\t0\t0.2\t0.8","AB\t0\t0\ta\t0.9\nAB\t0\t0\tb\t0.1\n"));
        assertTrue(Files.readString(dir.resolve("new/maxima.tsv")).contains("\tFAIL\n"));
        assertFalse(Files.readString(dir.resolve("new/snps.tsv")).contains("true"));
    }
}
