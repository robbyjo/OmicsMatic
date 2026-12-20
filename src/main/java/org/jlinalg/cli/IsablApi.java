/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.net.URI;
import java.net.URLDecoder;
import java.net.URLEncoder;
import java.net.http.HttpClient;
import java.net.http.HttpRequest;
import java.net.http.HttpResponse;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.time.Duration;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.CompletionStage;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.Flow;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.TimeoutException;
import java.util.stream.Collectors;

/** Read-only Isabl v1 listing for the Shah DLP analysis filters. */
final class IsablApi {
    private static final int MAX_PAGE_BYTES = 8 * 1024 * 1024;
    private static final int MAX_TOTAL_BYTES = 64 * 1024 * 1024;
    private static final int MAX_PAGES = 1000;
    private static final int MAX_ROWS = 200_000;
    private static final int MAX_URI = 8192;
    private static final Set<String> STATUSES = Set.of("SUCCEEDED", "FINISHED");

    private IsablApi() {}

    static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;

        Unavailable(String message) {
            super(message);
        }
    }

    static List<IsablAnalyses.Analysis> fetch(String apiRoot, String token, String application,
            String project, String individual) throws IOException, InterruptedException {
        if (token == null || !token.matches("[A-Za-z0-9._~+/=-]{1,1024}"))
            throw new Unavailable("Supply a valid private ISABL_API_TOKEN and retry.");
        URI endpoint = endpoint(apiRoot, token);
        Map<String, String> filters = new LinkedHashMap<>();
        filters.put("application__name", application);
        filters.put("targets__projects__title", project);
        filters.put("targets__sample__individual__identifier", individual);
        filters.put("status__in", "SUCCEEDED,FINISHED");
        for (String value : filters.values()) {
            if (value == null || value.isBlank() || value.length() > MAX_URI || value.contains(token)
                    || value.codePoints().anyMatch(Character::isISOControl))
                throw new IOException("Supply the application, project and individual as separate valid identifiers.");
        }
        HttpClient client = HttpClient.newBuilder().connectTimeout(Duration.ofSeconds(10))
                .followRedirects(HttpClient.Redirect.NEVER).build();
        List<IsablAnalyses.Analysis> rows = new ArrayList<>();
        Set<Long> seen = new HashSet<>();
        long count = -1;
        int remaining = MAX_TOTAL_BYTES;
        URI current = query(endpoint, filters);
        for (int pageNumber = 1; pageNumber <= MAX_PAGES; pageNumber++) {
            byte[] bytes = request(client, current, token, Math.min(remaining, MAX_PAGE_BYTES));
            remaining -= bytes.length;
            IsablAnalyses.Page page;
            try {
                page = IsablAnalyses.page(bytes);
            } catch (IOException | RuntimeException invalid) {
                throw new IOException("Invalid Isabl response. Check the v1 analysis listing format.");
            }
            if (pageNumber == 1) count = page.count();
            if (count > MAX_ROWS)
                throw new IOException("Too many Isabl analyses. Narrow the selection and retry.");
            if (count != page.count() || rows.size() + page.results().size() > count)
                throw new IOException("Isabl returned inconsistent counts. Retry with a stable selection.");
            for (var row : page.results()) {
                if (!application.equals(row.application()) || !STATUSES.contains(row.status()))
                    throw new IOException("Isabl returned an unexpected application or status. Check support for the requested filters.");
                if (!seen.add(row.pk()))
                    throw new IOException("Isabl returned duplicate analyses. Retry with a stable selection.");
                rows.add(row);
            }
            if (page.next() == null) {
                if (rows.size() != count)
                    throw new IOException("Isabl returned an incomplete listing. Retry the entire query.");
                return List.copyOf(rows);
            }
            if (page.results().isEmpty() || rows.size() >= count) throw badPage();
            current = next(endpoint, page.next(), filters, pageNumber + 1, rows.size());
        }
        throw new IOException("Too many Isabl pages. Narrow the selection and retry.");
    }

    private static URI endpoint(String root, String token) throws IOException {
        if (root != null && root.length() <= MAX_URI) {
            try {
                URI uri = URI.create(root);
                int port = uri.getPort();
                boolean test = "test-only".equals(token) && port > 0
                        && root.equals("http://127.0.0.1:" + port + "/api/v1/");
                if (("https".equalsIgnoreCase(uri.getScheme()) || test)
                        && uri.getHost() != null && uri.getRawUserInfo() == null
                        && port != 0 && port <= 65535 && !uri.getRawAuthority().endsWith(":")
                        && "/api/v1/".equals(uri.getRawPath())
                        && uri.getRawQuery() == null && uri.getRawFragment() == null)
                    return uri.resolve("analyses");
            } catch (IllegalArgumentException invalid) {
                // The URI parser's message may include credentials.
            }
        }
        throw new IOException("Set ISABL_API_URL to an absolute HTTPS v1 API root without credentials, query or fragment.");
    }

    private static URI query(URI endpoint, Map<String, String> params) throws IOException {
        String query = params.entrySet().stream()
                .map(e -> e.getKey() + "=" + URLEncoder.encode(e.getValue(), StandardCharsets.UTF_8))
                .collect(Collectors.joining("&"));
        if (endpoint.toASCIIString().length() + query.length() + 1 > MAX_URI)
            throw new IOException("Isabl query too long. Shorten the selection and retry.");
        return URI.create(endpoint + "?" + query);
    }

    // Rebuild every request from the original origin, filters and validated pagination numbers.
    private static URI next(URI endpoint, String next, Map<String, String> filters, int page, int offset)
            throws IOException {
        if (next.length() > MAX_URI) throw badPage();
        Map<String, String> params = new LinkedHashMap<>();
        try {
            URI link = URI.create(next);
            if (link.isAbsolute()) {
                if (!endpoint.getScheme().equalsIgnoreCase(link.getScheme())
                        || !endpoint.getRawAuthority().equalsIgnoreCase(link.getRawAuthority())) throw badPage();
            } else if (!next.startsWith("/api/v1/analyses?") && !next.startsWith("?")) {
                throw badPage();
            }
            if ((!next.startsWith("?") && !endpoint.getRawPath().equals(link.getRawPath()))
                    || link.getRawUserInfo() != null || link.getRawFragment() != null || link.getRawQuery() == null)
                throw badPage();
            for (String pair : link.getRawQuery().split("&", -1)) {
                int i = pair.indexOf('=');
                if (i <= 0) throw badPage();
                String key = URLDecoder.decode(pair.substring(0, i), StandardCharsets.UTF_8);
                String value = URLDecoder.decode(pair.substring(i + 1), StandardCharsets.UTF_8);
                if (params.putIfAbsent(key, value) != null) throw badPage();
            }
        } catch (IllegalArgumentException invalid) {
            throw badPage();
        }
        for (var filter : filters.entrySet()) {
            if (!filter.getValue().equals(params.remove(filter.getKey()))) throw badPage();
        }
        String limit = params.get("limit");
        if (limit != null && !limit.matches("[1-9][0-9]{0,8}")) throw badPage();
        boolean byOffset = Integer.toString(offset).equals(params.get("offset"));
        boolean byPage = Integer.toString(page).equals(params.get("page"));
        if (byPage == byOffset || params.size() != (limit == null ? 1 : 2)) throw badPage();
        Map<String, String> request = new LinkedHashMap<>(filters);
        request.putAll(params);
        return query(endpoint, request);
    }

    private static IOException badPage() {
        return new IOException("Invalid Isabl pagination. Check that the origin, resource and filters remain fixed and pages advance in order.");
    }

    private static byte[] request(HttpClient client, URI uri, String token, int limit)
            throws IOException, InterruptedException {
        HttpRequest request = HttpRequest.newBuilder(uri).GET().timeout(Duration.ofSeconds(30))
                .header("Accept", "application/json").header("Authorization", "Token " + token).build();
        var pending = client.sendAsync(request, response -> new BoundedBody(limit));
        HttpResponse<byte[]> response;
        try {
            // Also bound time spent receiving the body after the response headers arrive.
            response = pending.get(30, TimeUnit.SECONDS);
        } catch (InterruptedException interrupted) {
            pending.cancel(true);
            throw interrupted;
        } catch (TimeoutException timeout) {
            pending.cancel(true);
            throw new Unavailable("Isabl timed out. Check connectivity and retry.");
        } catch (ExecutionException failure) {
            for (Throwable cause = failure; cause != null; cause = cause.getCause()) {
                if (cause instanceof TooLarge)
                    throw new IOException("Isabl response too large. Narrow the selection or reduce the server page size.");
            }
            throw new Unavailable("Could not reach Isabl. Check connectivity, the API configuration and TLS trust.");
        }
        int status = response.statusCode();
        if (status == 401 || status == 403)
            throw new Unavailable("Isabl denied access (HTTP " + status + "). Check ISABL_API_TOKEN and project permissions.");
        if (status == 408 || status == 429 || status >= 500)
            throw new Unavailable("Isabl unavailable (HTTP " + status + "). Retry later.");
        if (status != 200)
            throw new IOException("Unexpected Isabl response (HTTP " + status + "). Check the API configuration. Redirects are disabled.");
        return response.body();
    }

    private static final class TooLarge extends IOException {
        private static final long serialVersionUID = 1L;
    }

    /** Cap even chunked responses before handing data to the accumulating subscriber. */
    private static final class BoundedBody implements HttpResponse.BodySubscriber<byte[]> {
        private final HttpResponse.BodySubscriber<byte[]> body = HttpResponse.BodySubscribers.ofByteArray();
        private Flow.Subscription subscription;
        private int remaining;

        BoundedBody(int limit) {
            remaining = limit;
        }

        @Override public CompletionStage<byte[]> getBody() { return body.getBody(); }
        @Override public void onComplete() { body.onComplete(); }
        @Override public void onError(Throwable error) { body.onError(error); }

        @Override public void onSubscribe(Flow.Subscription subscription) {
            this.subscription = subscription;
            body.onSubscribe(subscription);
        }

        @Override public void onNext(List<ByteBuffer> buffers) {
            for (ByteBuffer buffer : buffers) {
                if (buffer.remaining() > remaining) {
                    body.onError(new TooLarge());
                    subscription.cancel();
                    return;
                }
                remaining -= buffer.remaining();
            }
            body.onNext(buffers);
        }
    }
}
