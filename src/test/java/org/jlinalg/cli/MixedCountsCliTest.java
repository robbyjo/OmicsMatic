/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MixedCountsCliTest {
    @TempDir Path tmp;
    private static final String DATA="id\ty\tA\tB\ns1\t1\tX\t1\ns2\t2\tX\t2\ns3\t3\tY\t1\ns4\t4\tY\t2\n";
    private Path run(int code,String mode,String data,String... args) throws Exception {
        var d=tmp.resolve(UUID.randomUUID().toString());
        var in=tmp.resolve(UUID.randomUUID()+".tsv");
        if (data!=null) Files.writeString(in,data);
        var opts=new ArrayList<>(List.of(mode,"--input",in.toString(),"--out",d.toString()));
        opts.addAll(List.of(args));
        var log=new ByteArrayOutputStream();
        var stream=new PrintStream(log);
        assertEquals(code,MixedCountsCli.run(opts.toArray(String[]::new),stream,stream),log.toString());
        if (code!=0) {
            assertTrue(log.toString().contains(code==2?"FAIL2":"SKIP3"));
            try (var paths=Files.list(d)) {
                assertEquals(Set.of("WARNINGS.md","manifest.yaml","analysis-status.json"),
                        new HashSet<>(paths.map(p->p.getFileName().toString()).toList()));
            }
        }
        return d;
    }

    @Test void checksForRuntimeAndMissingTable() throws Exception {
        run(3,"fit",null);
        run(3,"fit",DATA,"--response","y","--family","compois","--terms","A,B","--factors","A",
                "--rscript",tmp.resolve("nonexistent-rscript.exe").toString());
    }
    @Test void rejectsSilentModelChanges() throws Exception {
        for (String[] opt:List.of(new String[]{"--report","reduced"},new String[]{"--pool","true"},
                new String[]{"--nsim","100"},new String[]{"--emmeans","A","--stratify","true"},
                new String[]{"--emmeans","B"},new String[]{"--coding","other"})) {
            var keys=new ArrayList<>(List.of("--response","y","--family","nbinom2","--terms","A,B","--factors","A"));
            keys.addAll(List.of(opt));
            run(2,"fit",DATA,keys.toArray(String[]::new));
        }
    }
    @Test void pooledFamiliesRequireExplicitChoices() throws Exception {
        Map<String,Object> design=Map.of("factors",List.of("group","time"),"test",List.of("group:time"));
        var args=new HashMap<>(Map.of("emmeans","group,time","stratify","true","pool","true","report","reduced"));
        assertThrows(IOException.class,()->MixedCountsCli.controls(design,args));
        args.put("adjust","sidak");
        var cfg=MixedCountsCli.controls(design,args);
        assertEquals("reduced",cfg.get("report"));
        assertEquals(true,cfg.get("pool"));
        assertEquals(List.of("group","time"),cfg.get("emmeans"));
    }
    @Test void bundledWorkerPresent() throws Exception {
        try (var in=MixedCountsCli.class.getResourceAsStream("/org/jlinalg/mixed-counts/fit.R")) {
            assertNotNull(in);
            String worker=new String(in.readAllBytes(),java.nio.charset.StandardCharsets.UTF_8);
            assertTrue(worker.contains("glmmTMB::glmmTMB("));
            assertTrue(worker.contains("DHARMa::simulateResiduals("));
        }
    }
    @Test void javaSummaryNeedsNoR() throws Exception {
        var d=run(0,"correlate","id\treference_p\talternative_p\na\t0.1\t0.2\nb\t0.4\t0.5\nc\t0.8\t0.7\n");
        assertTrue(Files.exists(d.resolve("correlation.tsv")));
        run(2,"correlate","id\treference_p\talternative_p\nbad\t2\t0.5\n");
    }
}
