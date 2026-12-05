/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.Arrays;
import java.util.Set;
import org.jlinalg.omics.MsigdbrHuman;

final class MsigdbrCli {
    private MsigdbrCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.equals(args, new String[]{"--help"})) {
            out.print("""
                msigdbr --bundle EXPORTED_DIRECTORY [--category C5] [--subcategory BP] --out NEW.tsv
                Query human MSigDB memberships using the original msigdbr 7.5.1 join and order.
                Omit both filters for all human rows. A subcategory matches its full name first,
                then the suffix after its last colon, within the requested category.
                Prepare the private bundle with Rscript tools/literature/msigdbr/export_7_5_1.R
                SOURCE.tar.gz NEW_BUNDLE using the original CRAN msigdbr_7.5.1.tar.gz archive.
                Output is escaped UTF-8 TSV with LF rows. See docs/literature/msigdbr/NATIVE.md.
                """);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("bundle", "category", "subcategory", "out"));
            Path bundle = Path.of(FollowupSupport.required(opts, "bundle"));
            Path target = Path.of(FollowupSupport.required(opts, "out")).toAbsolutePath();
            if (Files.exists(target, LinkOption.NOFOLLOW_LINKS)) throw new FileAlreadyExistsException(target.toString());
            for (String filename : new String[]{"bundle.properties", "sets.tsv", "memberships.tsv", "genes.tsv"}) {
                if (!Files.isRegularFile(bundle.resolve(filename))) {
                    err.println("SKIP3 Missing msigdbr bundle file " + filename
                            + ". Run tools/literature/msigdbr/export_7_5_1.R on the CRAN 7.5.1 archive and retry.");
                    return 3;
                }
            }
            Path temp = Files.createTempFile(target.getParent(), ".msigdbr-", ".tsv");
            long rows;
            try {
                try (Writer writer = new BufferedWriter(new OutputStreamWriter(Files.newOutputStream(temp),
                        StandardCharsets.UTF_8), 65536)) {
                    rows = MsigdbrHuman.query(bundle, opts.get("category"), opts.get("subcategory"), writer);
                }
                Files.move(temp, target);
            } finally {
                Files.deleteIfExists(temp);
            }
            out.println("Wrote " + rows + " human msigdbr 7.5.1 rows to " + target);
            return 0;
        } catch (AccessDeniedException e) {
            err.println("SKIP3 msigdbr access denied. Provide a readable bundle and writable output directory. " + e.getMessage());
            return 3;
        } catch (IOException | IllegalArgumentException e) {
            err.println("FAIL2 msigdbr query failed. Check the category, subcategory, release bundle and new output path. " + e.getMessage());
            return 2;
        }
    }
}
