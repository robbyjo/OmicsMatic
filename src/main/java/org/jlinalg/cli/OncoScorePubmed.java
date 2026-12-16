/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.net.URI;
import java.net.URLEncoder;
import java.net.http.HttpClient;
import java.net.http.HttpRequest;
import java.net.http.HttpResponse;
import java.nio.charset.StandardCharsets;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.time.Duration;
import java.time.ZonedDateTime;
import java.time.format.DateTimeFormatter;
import java.util.ArrayList;
import java.util.HexFormat;
import java.util.List;
import javax.xml.XMLConstants;
import javax.xml.parsers.DocumentBuilderFactory;
import org.w3c.dom.Element;
import org.w3c.dom.Node;
import org.xml.sax.SAXException;

/** Versioned PubMed search expressions and ESearch count interpretation. */
final class OncoScorePubmed {
    record Result(long reportedCount, long scoreCount, String translation, String notices) {}
    interface Source { byte[] fetch(String term) throws IOException, InterruptedException; }

    private OncoScorePubmed() {}

    static String template(boolean dated) throws IOException {
        String name = "/org/jlinalg/oncoscore/" + (dated ? "broad-dated.txt" : "broad.txt");
        try (var in = OncoScorePubmed.class.getResourceAsStream(name)) {
            if (in == null) throw new IOException("Missing bundled OncoScore 1.30.0 expression " + name);
            return new String(in.readAllBytes(), StandardCharsets.UTF_8).stripTrailing();
        }
    }

    static String term(String gene, String date, boolean cancer, String custom, String broad) {
        String limit = date.isEmpty() ? "" : "(0001/01/01[PDAT] : " + date + "[PDAT])";
        if (!cancer) return gene + "[All Fields]" + limit;
        if (custom != null) return gene + custom + limit;
        return gene + broad.replace("{date}", date);
    }

    static String sha(byte[] bytes) {
        try {
            return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(bytes));
        } catch (NoSuchAlgorithmException ex) {
            throw new IllegalStateException(ex);
        }
    }

    static String key(String term) { return sha(term.getBytes(StandardCharsets.UTF_8)); }

    private static String flat(String text) { return text.replaceAll("\\s+", " ").trim(); }

    static Result parse(byte[] xml) throws IOException {
        try {
            var f = DocumentBuilderFactory.newInstance();
            f.setFeature(XMLConstants.FEATURE_SECURE_PROCESSING, true);
            f.setAttribute(XMLConstants.ACCESS_EXTERNAL_DTD, "");
            f.setAttribute(XMLConstants.ACCESS_EXTERNAL_SCHEMA, "");
            f.setFeature("http://apache.org/xml/features/nonvalidating/load-external-dtd", false);
            f.setFeature("http://xml.org/sax/features/external-general-entities", false);
            f.setFeature("http://xml.org/sax/features/external-parameter-entities", false);
            f.setExpandEntityReferences(false);
            var parser = f.newDocumentBuilder();
            parser.setErrorHandler(new org.xml.sax.helpers.DefaultHandler() {
                @Override public void error(org.xml.sax.SAXParseException e) throws SAXException { throw e; }
                @Override public void fatalError(org.xml.sax.SAXParseException e) throws SAXException { throw e; }
            });
            Element root = parser.parse(new ByteArrayInputStream(xml)).getDocumentElement();
            if (!root.getTagName().equals("eSearchResult")) throw new IOException("Expected an NCBI eSearchResult document");
            long count = -1;
            String translation = "";
            boolean missingPhrase = false;
            List<String> notices = new ArrayList<>();
            for (Node node = root.getFirstChild(); node != null; node = node.getNextSibling()) {
                if (!(node instanceof Element e)) continue;
                switch (e.getTagName()) {
                    case "Count" -> {
                        if (count >= 0) throw new IOException("Duplicate top-level ESearch count");
                        count = Long.parseLong(e.getTextContent().trim());
                    }
                    case "QueryTranslation" -> translation = flat(e.getTextContent());
                    case "ERROR" -> throw new IOException("NCBI ESearch error: " + flat(e.getTextContent()));
                    case "ErrorList", "WarningList" -> {
                        for (Node child = e.getFirstChild(); child != null; child = child.getNextSibling()) {
                            if (child instanceof Element message) {
                                notices.add(message.getTagName() + "=" + flat(message.getTextContent()));
                                if (message.getTagName().equals("PhraseNotFound")) missingPhrase = true;
                            }
                        }
                    }
                    default -> { }
                }
            }
            if (count < 0) throw new IOException("Missing or invalid top-level ESearch count");
            String raw = new String(xml, StandardCharsets.UTF_8);
            boolean explicitList = raw.contains("<IdList>") && raw.contains("</IdList>");
            long scored = count == 0 && missingPhrase && !explicitList ? -1 : count;
            return new Result(count, scored, translation, String.join(" | ", notices));
        } catch (IOException ex) {
            throw ex;
        } catch (Exception ex) {
            throw new IOException("Invalid ESearch XML response: " + ex.getMessage(), ex);
        }
    }

    static final class Network implements Source {
        private final HttpClient http = HttpClient.newBuilder().connectTimeout(Duration.ofSeconds(15)).build();
        private long lastStart;

        private long delay(String header, int attempt) {
            if (!header.isEmpty()) {
                try { return Math.max(1, Long.parseLong(header)); } catch (NumberFormatException ignored) { }
                try {
                    return Math.max(1, Duration.between(java.time.Instant.now(), ZonedDateTime.parse(header,
                            DateTimeFormatter.RFC_1123_DATE_TIME).toInstant()).toSeconds());
                } catch (java.time.DateTimeException ignored) { }
            }
            return 1L << attempt;
        }

        @Override public byte[] fetch(String term) throws IOException, InterruptedException {
            String url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmode=xml&retmax=1"
                    + "&tool=OmicsMatic&term=" + URLEncoder.encode(term, StandardCharsets.UTF_8);
            var request = HttpRequest.newBuilder(URI.create(url)).timeout(Duration.ofSeconds(35))
                    .header("User-Agent", "OmicsMatic-PubMed").GET().build();
            for (int attempt = 0; attempt < 3; attempt++) {
                long remaining = 450_000_000L - (System.nanoTime() - lastStart);
                if (lastStart != 0 && remaining > 0) java.util.concurrent.TimeUnit.NANOSECONDS.sleep(remaining);
                lastStart = System.nanoTime();
                HttpResponse<byte[]> response;
                try {
                    response = http.send(request, HttpResponse.BodyHandlers.ofByteArray());
                } catch (IOException ex) {
                    if (attempt == 2) throw ex;
                    Thread.sleep(1000L << attempt);
                    continue;
                }
                int status = response.statusCode();
                if (status == 200) return response.body();
                if ((status != 408 && status != 429 && status < 500) || attempt == 2)
                    throw new IOException("PubMed ESearch returned HTTP " + status);
                long seconds = delay(response.headers().firstValue("Retry-After").orElse(""), attempt);
                if (seconds > 60) throw new IOException("PubMed requested a retry after " + seconds + " seconds");
                Thread.sleep(seconds * 1000);
            }
            throw new IOException("PubMed ESearch retries exhausted");
        }
    }
}
