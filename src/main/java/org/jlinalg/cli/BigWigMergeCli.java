/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.genetics.BigWigMerge;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.AccessDeniedException;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Locale;
import java.util.StringTokenizer;

/** Local UCSC bigWigMerge v2, with a new-file output contract. */
public final class BigWigMergeCli {
    private BigWigMergeCli() {}

    public static final String HELP = """
        bigwig-merge --input A.bw --input B.bw [--input C.bw ...] --out NEW.bedGraph
        bigwig-merge --input-list FILE [--input-list FILE ...] --out NEW.bedGraph
          [--max] [--clip D] [--adjust D] [--threshold D]
        Kent syntax: bigwig-merge [-max] [-clip=D] [-adjust=D] [-threshold=D]
          [-inList] INPUT... NEW.bedGraph
        Read local full-resolution BigWig v4 values, in input order. Repeated input tracks
        contribute repeatedly. Lists contain whitespace-separated paths relative to the
        current directory; '#' and quotation marks are literal filename characters.
        Raw signal starts at zero on every base of the union of chromosome dictionaries.
        Clip each stored value from above, then sum in double precision or take the maximum.
        Coalesce equal raw results, add adjust (default 0), and print only results strictly above
        threshold (default 0), including qualifying uncovered bases. Output is headerless bedGraph.
        Use compatible assemblies and a new output file in an existing writable directory.
        """;

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && (args[0].equals("--help") || args[0].equals("-h"))) {
            out.print(HELP);
            return 0;
        }
        try {
            Request request = parse(args);
            Path dest = request.output.toAbsolutePath();
            if (Files.exists(dest, LinkOption.NOFOLLOW_LINKS)) throw new FileAlreadyExistsException(dest.toString());
            if (!Files.isDirectory(dest.getParent())) throw new IOException("Output directory does not exist: " + dest.getParent());
            Path tmp = Files.createTempFile(dest.getParent(), ".bigwig-merge-", ".tmp");
            BigWigMerge.Result result;
            try {
                try (var writer = Files.newBufferedWriter(tmp, StandardCharsets.UTF_8)) {
                    result = BigWigMerge.write(request.inputs, request.settings, writer);
                }
                Files.move(tmp, dest);
            } finally {
                Files.deleteIfExists(tmp);
            }
            if (result.intervals() == 0)
                err.println("WARNING: empty bedGraph. Check the input list, raw signal, threshold and adjustment.");
            out.println("Wrote " + result.intervals() + " intervals from " + request.inputs.size()
                + " BigWigs across " + result.chromosomes() + " chromosomes to " + dest);
            return 0;
        } catch (AccessDeniedException failure) {
            err.println("SKIP3. Supply readable local BigWigs/lists and a writable output directory. " + failure);
            return 3;
        } catch (IOException | IllegalArgumentException failure) {
            err.println("FAIL2. Check BigWig v4 inputs, options, shared chromosome lengths and a new output path. " + failure);
            return 2;
        }
    }

    private record Request(List<Path> inputs, Path output, BigWigMerge.Settings settings) {}

    private static Request parse(String[] args) throws IOException {
        var files = new ArrayList<Path>();
        var lists = new ArrayList<Path>();
        var positional = new ArrayList<Path>();
        var flags = new HashSet<String>();
        Path output = null;
        boolean inList = false, maximum = false;
        double clip = 1.7e308, adjust = 0, threshold = 0;
        for (int i = 0; i < args.length; i++) {
            String token = args[i];
            if (!token.startsWith("-")) {
                positional.add(Path.of(token));
                continue;
            }
            int eq = token.indexOf('=');
            String key = (eq < 0 ? token : token.substring(0, eq)).replaceFirst("^-{1,2}", "");
            if (key.equals("inList")) key = "in-list";
            if (!key.equals("input") && !key.equals("input-list") && !flags.add(key))
                throw new IOException("Duplicate option: " + token);
            if (key.equals("max") || key.equals("in-list")) {
                if (eq >= 0) throw new IOException("Boolean switch takes no value: " + token);
                if (key.equals("max")) maximum = true;
                else inList = true;
                continue;
            }
            if (!List.of("input","input-list","out","clip","adjust","threshold").contains(key))
                throw new IOException("Unknown option: " + token);
            if (eq < 0 && ++i == args.length) throw new IOException("Missing value for " + token);
            String value = eq < 0 ? args[i] : token.substring(eq + 1);
            if (value.isEmpty()) throw new IOException("Empty option value: " + token);
            switch (key) {
                case "input" -> files.add(Path.of(value));
                case "input-list" -> lists.add(Path.of(value));
                case "out" -> output = Path.of(value);
                case "clip" -> clip = number(value);
                case "adjust" -> adjust = number(value);
                case "threshold" -> threshold = number(value);
                default -> throw new AssertionError(key);
            }
        }
        if (!positional.isEmpty()) {
            if (!files.isEmpty() || !lists.isEmpty() || output != null)
                throw new IOException("Use either positional paths or named input/output options");
            output = positional.remove(positional.size() - 1);
            if (inList) lists.addAll(positional);
            else files.addAll(positional);
        } else if (inList) {
            throw new IOException("For named options, supply --input-list FILE");
        }
        if (output == null) throw new IOException("Missing output: supply --out NEW.bedGraph");
        if (!lists.isEmpty() && !files.isEmpty()) throw new IOException("Choose --input or --input-list");
        if (lists.isEmpty() && files.size() < 2) throw new IOException("Supply at least two BigWigs, or use --input-list FILE");
        for (Path list : lists) {
            try (var lines = Files.newBufferedReader(list, StandardCharsets.UTF_8)) {
                String line;
                while ((line = lines.readLine()) != null) {
                    var names = new StringTokenizer(line, " \t\r\n\f\u000b");
                    while (names.hasMoreTokens()) files.add(Path.of(names.nextToken()));
                }
            }
        }
        return new Request(files, output, new BigWigMerge.Settings(maximum, clip, adjust, threshold));
    }

    private static double number(String value) {
        return switch (value.toLowerCase(Locale.ROOT)) {
            case "nan", "+nan", "-nan" -> Double.NaN;
            case "inf", "+inf", "infinity", "+infinity" -> Double.POSITIVE_INFINITY;
            case "-inf", "-infinity" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(value);
        };
    }
}
