/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.io.PrintStream;
import java.net.URI;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class XenaFetchCli {
    static final String HELP = """
            xena fetch --hub HTTPS_URL --dataset EXACT_DATASET --features IDS.txt --out NEW
              [--samples IDS.txt] [--reuse PRIOR_FETCH] [--offline true|false]
            Supply one literal probe/feature or specimen identifier per line. By default the hub's
            sample inventory defines specimen order. A sample list requests its own order.
            expression.tsv is a feature-by-specimen matrix in the dataset's published units;
            metadata.json describes its edition. samples.tsv and features.tsv identify absent IDs.
            Quantitative missing values remain NA. Use expression.tsv with xena compare.
            An unavailable hub or incomplete offline snapshot returns 3. Reuse its output in
            a fresh run to resume from source- and checksum-verified responses.
            """;
    private static final Set<String> OPTIONS = Set.of("hub","dataset","features","samples","out","reuse","offline");
    private XenaFetchCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        return run(args, out, err, new XenaResponses.Network());
    }

    static int run(String[] args, PrintStream out, PrintStream err, XenaResponses.Source source) {
        if (args.length < 2 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            URI endpoint = endpoint(FollowupSupport.required(options, "hub"));
            String dataset = FollowupSupport.required(options, "dataset");
            XenaExpression.validateId(dataset);
            Path features = Path.of(FollowupSupport.required(options, "features"));
            Path reuse = options.containsKey("reuse") ? Path.of(options.get("reuse")) : null;
            String flag = options.getOrDefault("offline", "false");
            if (!Set.of("true","false").contains(flag)) throw new IOException("--offline must be true or false");
            boolean offline = flag.equals("true");
            if (offline && reuse == null) throw new IOException("--offline true requires --reuse PRIOR_FETCH");
            var warnings = new ArrayList<String>();
            int[] code = {0};
            FollowupSupport.externalTransaction(options,"xena fetch",(dir, manifest) -> {
                manifest.put("endpoint", endpoint.toString());
                manifest.put("dataset", dataset);
                try {
                    List<String> selected = identifiers(features);
                    List<String> samples = options.containsKey("samples") ? identifiers(Path.of(options.get("samples"))) : null;
                    var cache = new XenaResponses(endpoint, dir, reuse, offline, source);
                    new XenaExpression(dataset, cache).fetch(dataset, selected, samples, dir, warnings, manifest);
                } catch (NoSuchFileException ex) {
                    warnings.add("SKIP3. Restore the missing input " + ex.getFile() + " and rerun into a new directory.");
                    code[0] = 3;
                } catch (XenaResponses.Unavailable ex) {
                    warnings.add("SKIP3. " + ex.getMessage() + ". Check the identifiers, restore access or reuse the saved responses in a fresh run.");
                    code[0] = 3;
                } catch (InterruptedException ex) {
                    Thread.currentThread().interrupt();
                    warnings.add("SKIP3. Retrieval interrupted. Resume from the saved responses into a new directory.");
                    code[0] = 3;
                } catch (Exception ex) {
                    warnings.add("FAIL2. " + ex.getMessage() + ". Check the dataset, input identifiers and saved response hashes.");
                    code[0] = 2;
                }
                String status = code[0] == 3 ? "skipped" : code[0] == 2 ? "failed" :
                        warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("status", status);
                manifest.put("warnings", warnings);
                Files.writeString(dir.resolve("analysis-status.json"), new Gson().toJson(Map.of("status",status,"exit_code",code[0])) + "\n");
                if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"), "# Xena fetch " + status + "\n\n" + String.join("\n\n", warnings) + "\n");
            });
            warnings.forEach(err::println);
            if (code[0] == 0) out.println("Wrote Xena expression data to " + options.get("out"));
            return code[0];
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See xena fetch --help.");
            return 2;
        }
    }

    private static URI endpoint(String value) throws IOException {
        URI hub = URI.create(value);
        if (hub.getHost() == null || hub.getUserInfo() != null || hub.getQuery() != null || hub.getFragment() != null)
            throw new IOException("--hub requires a base URL without credentials, query or fragment");
        boolean local = Set.of("localhost","127.0.0.1","[::1]").contains(hub.getHost());
        if (!"https".equalsIgnoreCase(hub.getScheme()) && !(local && "http".equalsIgnoreCase(hub.getScheme())))
            throw new IOException("Use HTTPS for a remote hub, or HTTP for a local hub");
        return URI.create(value.replaceAll("/+$", "") + "/data/");
    }

    private static List<String> identifiers(Path file) throws IOException {
        var ids = new LinkedHashSet<String>();
        for (String line : Files.readAllLines(file)) {
            XenaExpression.validateId(line);
            if (!ids.add(line)) throw new IOException("Duplicate identifier in " + file + ": " + line);
        }
        if (ids.isEmpty()) throw new IOException("Empty identifier list " + file);
        return List.copyOf(ids);
    }
}
