/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.net.URI;
import java.net.HttpURLConnection;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.Map;

final class HaploRegSource {
    static final String ENDPOINT="https://pubs.broadinstitute.org/mammals/haploreg/haploreg.php";
    static final String MANIFEST="rsid\tpopulation\tthreshold\tprovider\tsha256";
    static final String PROVIDER="Broad-HaploReg-v4.2";
    private static final int MAX_BYTES=16*1024*1024;

    record Entry(String population,String threshold,String sha256) {}
    static class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String msg) { super(msg); }
    }
    private final Path snapshot;
    private final Map<String,Entry> entries=new LinkedHashMap<>();
    private final int timeout;

    HaploRegSource(Path snapshot,boolean network,int timeout,String expectedManifest) throws IOException {
        this.snapshot=snapshot;
        this.timeout=timeout;
        if (snapshot==null && !network) throw new Unavailable("Network lookup was not enabled and no snapshot was supplied.");
        if (snapshot!=null && network) throw new IOException("Choose either a saved snapshot or live network access.");
        if (snapshot==null && expectedManifest!=null) throw new IOException("--snapshot-sha256 requires --snapshot.");
        if (snapshot==null) {
            String form=new String(request(null,2*1024*1024),StandardCharsets.ISO_8859_1);
            if (!form.contains("<title>HaploReg v4.2</title>"))
                throw new Unavailable("The Broad endpoint did not identify itself as HaploReg v4.2.");
            return;
        }
        Path manifest=snapshot.resolve("manifest.tsv");
        if (!Files.isRegularFile(manifest)) throw new Unavailable("Missing saved source manifest: "+manifest);
        if (expectedManifest!=null && !FollowupSupport.hash(manifest).equals(expectedManifest)) throw new IOException("Snapshot manifest SHA-256 differs.");
        if (Files.size(manifest)>4194304) throw new IOException("Snapshot manifest exceeds 4 MiB.");
        try (var reader=Files.newBufferedReader(manifest)) {
            if (!MANIFEST.equals(reader.readLine())) throw new IOException("Unrecognized snapshot header.");
            for (String line; (line=reader.readLine())!=null;) {
                String[] f=line.split("\\t",-1);
                if (f.length!=5 || !f[0].matches("rs[0-9]+") || !f[3].equals(PROVIDER) || !f[4].matches("[a-f0-9]{64}")
                    || entries.putIfAbsent(f[0],new Entry(f[1],f[2],f[4]))!=null) throw new IOException("Invalid or duplicate source manifest entry.");
            }
        }
    }

    void fetch(String id,String pop,String threshold,Path output) throws IOException,InterruptedException {
        if (snapshot!=null) {
            Entry e=entries.get(id);
            if (e==null) throw new Unavailable("The snapshot has no response for "+id);
            if (!e.population().equals(pop) || !e.threshold().equals(threshold)) throw new IOException("Snapshot population or LD threshold differs for "+id);
            Path file=snapshot.resolve(id+".tsv");
            if (!Files.isRegularFile(file)) throw new Unavailable("Missing response file for "+id);
            if (Files.size(file)>MAX_BYTES) throw new IOException("Response exceeds 16 MiB for "+id);
            Files.copy(file,output);
            if (!FollowupSupport.hash(output).equals(e.sha256())) throw new IOException("Snapshot response SHA-256 differs for "+id);
            return;
        }
        // All variable fields are restricted to the server's enumerated tokens and numeric rsIDs.
        String params="query="+id+"&ldThresh="+threshold+"&ldPop="+pop+"&epi=vanilla&cons=both&genetypes=both&trunc=1000&oligo=1000&output=text&submit=Submit";
        Files.write(output,request(params,MAX_BYTES));
    }

    private byte[] request(String params,int limit) throws IOException {
        var connection=(HttpURLConnection)URI.create(ENDPOINT).toURL().openConnection();
        connection.setConnectTimeout(timeout*1000); connection.setReadTimeout(timeout*1000);
        connection.setInstanceFollowRedirects(false);
        if (params!=null) {
            connection.setRequestMethod("POST"); connection.setDoOutput(true);
            connection.setRequestProperty("Content-Type","application/x-www-form-urlencoded");
        }
        connection.setRequestProperty("User-Agent","OmicsMatic-HaploReg/1");
        byte[] bytes;
        try {
            if (params!=null) try (var body=connection.getOutputStream()) { body.write(params.getBytes(StandardCharsets.US_ASCII)); }
            int status=connection.getResponseCode();
            if (status!=200) throw new IOException("HTTP "+status);
            try (var stream=connection.getInputStream()) { bytes=stream.readNBytes(limit+1); }
        } catch (IOException e) { throw new Unavailable("HaploReg request failed: "+e.getMessage()); }
        finally { connection.disconnect(); }
        if (bytes.length>limit) throw new IOException("HaploReg response exceeds the "+limit+" byte limit.");
        return bytes;
    }
}
