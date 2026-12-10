/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import java.io.IOException;
import java.nio.file.*;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.*;

/** Binds use of original-store precision to the exact products of import-original. */
final class ApexStorePrecision {
    static final String FILENAME="apex-import.json";
    private static final String FORMAT="omicsmatic-apex-store-import-v1";
    private static final Gson JSON=new GsonBuilder().setPrettyPrinting().create();
    private ApexStorePrecision() {}

    static void write(Path folder,Map<String,Object> metadata) throws IOException {
        var receipt=new LinkedHashMap<String,Object>();
        receipt.put("format",FORMAT);receipt.put("producer","apex-qtl import-original");
        for (String key:List.of("source_commit","source_sha256","driver_sha256","cohort_files_sha256","scores_sha256",
                "covariance_sha256","build","genes_sha256","studies_sha256")) receipt.put(key,Objects.requireNonNull(metadata.get(key),key));
        Files.writeString(folder.resolve(FILENAME),JSON.toJson(receipt)+"\n");
    }
    static String packagedReaderHash() throws IOException {
        try (var stream=ApexStorePrecision.class.getResourceAsStream("/org/jlinalg/cli/apex2r-import.R")) {
            if (stream==null) throw new IOException("Missing original reader driver in JAR");
            return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(stream.readAllBytes()));
        } catch (NoSuchAlgorithmException impossible) {throw new IllegalStateException(impossible);}
    }
    static Path resolve(String supplied,Path scores,Path covariance) {
        if (supplied!=null) return Path.of(supplied);
        Path dir=scores.toAbsolutePath().normalize().getParent();
        Path sibling=dir.resolve(FILENAME);
        return dir.equals(covariance.toAbsolutePath().normalize().getParent()) && Files.isRegularFile(sibling) ? sibling : null;
    }
    static String verify(Path path,String scoresHash,String covarianceHash) throws IOException {
        String message="Original-store receipt does not match these exact score/covariance files and the pinned reader. Restore all import products or rerun import-original.";
        try {
            var obj=JsonParser.parseString(Files.readString(path)).getAsJsonObject();
            if (!FORMAT.equals(obj.get("format").getAsString()) || !"apex-qtl import-original".equals(obj.get("producer").getAsString())
                    || !Apex2rCli.COMMIT.equals(obj.get("source_commit").getAsString()) || !JSON.toJsonTree(Apex2rCli.PINS).equals(obj.get("source_sha256"))
                    || !packagedReaderHash().equals(obj.get("driver_sha256").getAsString()) || !scoresHash.equals(obj.get("scores_sha256").getAsString())
                    || !covarianceHash.equals(obj.get("covariance_sha256").getAsString())) throw new IOException(message);
            JsonObject cohorts=obj.getAsJsonObject("cohort_files_sha256");
            if (cohorts.size()==0) throw new IOException(message);
            for (var c:cohorts.entrySet()) {
                var members=c.getValue().getAsJsonObject();
                for (String k:List.of(".vcov.bin",".vcov.idx.gz",".cis_gene_table.txt.gz",".cis_sumstats.txt.gz"))
                    if (!members.get(k).getAsString().matches("[a-f0-9]{64}")) throw new IOException(message);
            }
            for (String key:List.of("genes_sha256","studies_sha256"))
                if (!obj.get(key).getAsString().matches("[a-f0-9]{64}")) throw new IOException(message);
            String build=obj.get("build").getAsString();
            if (build.isBlank()) throw new IOException(message);
            return build;
        } catch (JsonParseException | IllegalStateException | NullPointerException | UnsupportedOperationException ex) {
            throw new IOException(message,ex);
        }
    }
}
