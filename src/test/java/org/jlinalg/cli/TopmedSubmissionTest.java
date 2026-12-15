/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.*;
import java.net.http.HttpResponse;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

class TopmedSubmissionTest {
    @TempDir Path tmp;
    private Map<String,String> options(String out) {
        return new HashMap<>(Map.of("out",tmp.resolve(out).toString(),"panel","topmed-r3",
                "build","hg38","population","all","job-name","artificial-test"));
    }
    private Path vcf(String name) throws IOException {
        Path file=tmp.resolve(name);
        try (var out=new BlockCompressedOutputStream(file.toFile())) {
            out.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n".getBytes(StandardCharsets.UTF_8));
        }
        return file;
    }
    @Test void preparesInputsAndProtectsExistingReceipt() throws Exception {
        vcf("chr19.vcf.gz"); vcf("chr20.vcf.gz");
        Files.writeString(tmp.resolve("files"),"chr19.vcf.gz\nchr20.vcf.gz\n");
        var opts=options("receipt");
        opts.put("files",tmp.resolve("files").toString());
        assertEquals(0,TopmedSubmission.run(false,opts,System.out,System.err));
        String receipt=Files.readString(tmp.resolve("receipt/analysis-status.json"));
        assertTrue(receipt.contains("prepared"));
        assertTrue(receipt.contains(FollowupSupport.hash(tmp.resolve("chr20.vcf.gz"))));
        assertThrows(FileAlreadyExistsException.class,()->TopmedSubmission.run(true,opts,System.out,System.err));
        assertEquals(receipt,Files.readString(tmp.resolve("receipt/analysis-status.json")));
    }
    @Test void unavailablePanelAndTokenReturnRecoveryActions() throws Exception {
        var historical=options("historical");
        historical.put("panel","topmed-r2");
        assertEquals(3,TopmedSubmission.run(true,historical,System.out,System.err));
        assertTrue(Files.readString(tmp.resolve("historical/WARNINGS.md")).contains("historical job results"));
        var current=options("current");
        current.put("vcf",vcf("chr20.vcf.gz").toString());
        current.put("token-env","OM_TEST_ABSENT_"+UUID.randomUUID().toString().replace("-",""));
        assertEquals(3,TopmedSubmission.run(true,current,System.out,System.err));
        assertTrue(Files.readString(tmp.resolve("current/WARNINGS.md")).contains("Set your own"));
    }
    @Test void sendsOnlyEnabledCloudgeneCheckboxes() throws Exception {
        var opts = options("checkbox");
        opts.put("meta", "false");
        assertFalse(TopmedSubmission.fields(opts).containsKey("meta"));
        assertFalse(TopmedSubmission.fields(opts).containsKey("aesEncryption"));
        opts.put("aes-encryption", "true");
        assertEquals("True", TopmedSubmission.fields(opts).get("aesEncryption"));
        opts.put("meta", "true");
        assertEquals("True", TopmedSubmission.fields(opts).get("meta"));
    }

    @Test void streamsExactMultipartAndRecognizesJobIds() throws Exception {
        Path file=vcf("chr20.vcf.gz");
        var publisher=TopmedSubmission.multipart(Map.of("refpanel","topmed-r3"),List.of(file),"test");
        var receiver=HttpResponse.BodySubscribers.ofByteArray();
        publisher.subscribe(new java.util.concurrent.Flow.Subscriber<>() {
            public void onSubscribe(java.util.concurrent.Flow.Subscription s) { receiver.onSubscribe(s); }
            public void onNext(java.nio.ByteBuffer b) { receiver.onNext(List.of(b)); }
            public void onError(Throwable t) { receiver.onError(t); }
            public void onComplete() { receiver.onComplete(); }
        });
        byte[] bytes=receiver.getBody().toCompletableFuture().get();
        var expected=new ByteArrayOutputStream();
        expected.write(("--test\r\nContent-Disposition: form-data; name=\"refpanel\"\r\n\r\ntopmed-r3\r\n"+
            "--test\r\nContent-Disposition: form-data; name=\"files\"; filename=\"chr20.vcf.gz\"\r\nContent-Type: application/octet-stream\r\n\r\n").getBytes(StandardCharsets.US_ASCII));
        expected.write(Files.readAllBytes(file));
        expected.write("\r\n--test--\r\n".getBytes(StandardCharsets.US_ASCII));
        assertArrayEquals(expected.toByteArray(),bytes);
        assertEquals(bytes.length,publisher.contentLength());
        assertEquals("job-100",TopmedSubmission.acceptedId(200,"{\"success\":true,\"id\":\"job-100\"}"));
        for (String body:List.of("{}","[]","{\"success\":false,\"id\":\"job-1\"}","{\"success\":\"true\",\"id\":\"job-1\"}"))
            assertThrows(IOException.class,()->TopmedSubmission.acceptedId(200,body));
    }
}
