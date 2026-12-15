/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.sun.net.httpserver.HttpServer;
import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.net.InetSocketAddress;
import java.net.URI;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MichiganImputationOriginalTest {
    @TempDir Path temp;
    private static final String LABEL="Michigan Imputation Server (Minimac4) 1.7.3";
    private static final String JOB="job-fixture";
    private static final String META="""
            {"id":"job-fixture","application":"Michigan Imputation Server (Minimac4) 1.7.3","state":4,
            "outputParams":[{"files":[{"name":"chr1.zip","hash":"private-fixture","size":"3 bytes"}]}]}
            """;

    @Test void importsExactReleaseAndKeepsOriginalBytes() throws Exception {
        Path meta=Files.writeString(temp.resolve("job.json"),META);
        Path bytes=Files.write(temp.resolve("chr1.zip"),new byte[]{1,2,3});
        Map<String,String> opts=Map.of("job-id",JOB,"file","chr1.zip","metadata",meta.toString(),
                "result-file",bytes.toString(),"sha256",FollowupSupport.hash(bytes),"expected-application",LABEL);
        var manifest=new LinkedHashMap<String,Object>();
        MichiganImputationOriginal.run(opts,temp,manifest,new ArrayList<>());
        assertEquals("Michigan Imputation Server v2",manifest.get("protocol"));
        assertEquals(LABEL,manifest.get("upstream_application"));
        assertArrayEquals(new byte[]{1,2,3},Files.readAllBytes(temp.resolve("files/chr1.zip")));
        assertFalse(manifest.toString().contains("private-fixture"));
    }

    @Test void wrongHistoricalLabelFailsBeforeOutputTransfer() throws Exception {
        Path meta=Files.writeString(temp.resolve("job.json"),META);
        var opts=Map.of("job-id",JOB,"file","chr1.zip","metadata",meta.toString(),
                "result-file",temp.resolve("missing-result").toString(),"expected-application","another release");
        assertTrue(assertThrows(IOException.class,()->MichiganImputationOriginal.run(opts,temp,new HashMap<>(),new ArrayList<>()))
                .getMessage().contains("application label"));
        assertFalse(Files.exists(temp.resolve("files")));
    }

    @Test void replaysGenuineGetShapeWithSimulatedMichiganResult() throws Exception {
        var requests=new ArrayList<String>();
        var server=HttpServer.create(new InetSocketAddress("127.0.0.1",0),0);
        server.createContext("/",exchange->{
            String path=exchange.getRequestURI().getPath();
            requests.add(exchange.getRequestMethod()+" "+path+" "+exchange.getRequestHeaders().getFirst("X-Auth-Token"));
            byte[] payload=path.equals("/api/v2/jobs/"+JOB)?META.getBytes(StandardCharsets.UTF_8):new byte[]{1,2,3};
            exchange.sendResponseHeaders(200,payload.length);
            try(var out=exchange.getResponseBody()){out.write(payload);}
        });
        server.start();
        try {
            var manifest=new HashMap<String,Object>();
            TopmedOriginal.fetch(Map.of("job-id",JOB,"file","chr1.zip"),temp,manifest,new ArrayList<>(),
                    URI.create("http://127.0.0.1:"+server.getAddress().getPort()),"artificial","Michigan");
            assertEquals(List.of("GET /api/v2/jobs/job-fixture artificial","GET /share/results/private-fixture/chr1.zip artificial"),requests);
            assertEquals("authenticated service GET",manifest.get("retrieval"));
        } finally {server.stop(0);}
    }

    @Test void constructsTypedMichiganFormAndRejectsHistoricalSubstitution() throws Exception {
        var opts=new HashMap<>(Map.of("panel","hrc-r1.1","build","hg19","population","eur","phasing","beagle",
                "r2-filter","0.001","aes-encryption","true","meta","false","job-name","unit"));
        var form=MichiganImputationOriginal.fields(opts);
        assertEquals("hrc-r1.1",form.get("refpanel"));assertEquals("True",form.get("aesEncryption"));
        assertEquals("0.001",form.get("r2Filter"));assertFalse(form.containsKey("meta"));
        opts.put("panel","topmed-r2");
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->MichiganImputationOriginal.fields(opts));
        opts.put("panel","gasp-v2");assertThrows(IOException.class,()->MichiganImputationOriginal.fields(opts));
        opts.put("panel","hrc-r1.1");opts.put("r2-filter","0.42");assertThrows(IOException.class,()->MichiganImputationOriginal.fields(opts));
    }

    @Test void comparesPanelVersionsAndExactPopulationBindings() throws Exception {
        String key="apps@hrc-r1.1@2016";
        String catalog="""
           {"params":[{"id":"refpanel","values":[{"key":"apps@hrc-r1.1@2016"}]},
           {"id":"population","values":[{"key":"apps@hrc-r1.1@2016","values":[{"key":"eur"}]}]}]}
           """;
        assertEquals(key,MichiganImputationOriginal.selectPanel(catalog,"hrc-r1.1","eur"));
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->MichiganImputationOriginal.selectPanel(catalog,"hrc-r1.1","afr"));
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->MichiganImputationOriginal.selectPanel(catalog,"hrc","eur"));
    }

    @Test void namedSubmitDefaultsToOfflinePreparation() throws Exception {
        Path vc=temp.resolve("s.vcf.gz");
        try(var out=new BlockCompressedOutputStream(vc.toFile())){
            out.write("##fileformat=VCFv4.2\n".getBytes(StandardCharsets.US_ASCII));
        }
        Path dest=temp.resolve("receipt");
        var opts=Map.of("panel","1000g-phase-3-v5","build","hg38","population","eur","vcf",vc.toString(),"out",dest.toString(),
                "token-env","MICHIGAN_FIXTURE_ABSENT");
        try(var sink=new PrintStream(OutputStream.nullOutputStream())){
            assertEquals(0,MichiganImputationOriginal.submit(true,opts,sink,sink));
        }
        String receipt=Files.readString(dest.resolve("analysis-status.json"));
        assertTrue(receipt.contains("\"status\":\"prepared\""));assertTrue(receipt.contains(MichiganImputationOriginal.SUBMIT.toString()));
        assertFalse(receipt.contains("MICHIGAN_FIXTURE_ABSENT"));
    }
}
