/* SPDX-License-Identifier: GPL-3.0-or-later
 * Yak blocked Bloom selection and YAK2 semantics adapted under META-INF/licenses/yak.txt. */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.Arrays;
import org.jlinalg.assembly.HifiasmYak;

/** Prefix-partitioned ten-bit counts. An extra in-memory bit distinguishes absent keys from zero counts. */
final class YakDatabase {
    private final int k, prefix, mask;
    private final Bucket[] buckets;

    YakDatabase(int k, int prefix) {
        this.k = k;
        this.prefix = prefix;
        this.buckets = new Bucket[1 << prefix];
        this.mask = buckets.length - 1;
    }

    private static final class Bucket {
        long[] keys = new long[4];
        short[] values = new short[4];
        int size;

        private int slot(long key) {
            int mask = keys.length - 1;
            int pos = (int)(key ^ (key >>> 32)) & mask;
            while (values[pos] != 0 && keys[pos] != key) pos = (pos + 1) & mask;
            return pos;
        }

        int entry(long key, boolean create) {
            int pos = slot(key);
            if (values[pos] != 0) return pos;
            if (!create) return -1;
            if (size == keys.length - (keys.length >>> 2)) {
                long[] oldKeys = keys;
                short[] oldValues = values;
                keys = new long[Math.multiplyExact(keys.length, 2)];
                values = new short[keys.length];
                for (int i = 0; i < oldValues.length; i++) {
                    if (oldValues[i] != 0) {
                        int newPos = slot(oldKeys[i]);
                        keys[newPos] = oldKeys[i];
                        values[newPos] = oldValues[i];
                    }
                }
                pos = slot(key);
            }
            keys[pos] = key;
            values[pos] = 1;
            size++;
            return pos;
        }
    }

    private Bucket bucket(int index) {
        if (buckets[index] == null) buckets[index] = new Bucket();
        return buckets[index];
    }

    private void increment(long hash, boolean create) {
        int index = (int)hash & mask;
        Bucket b = create ? bucket(index) : buckets[index];
        if (b == null) return;
        int slot = b.entry(hash >>> prefix, create);
        if (slot >= 0 && b.values[slot] <= 1023) b.values[slot]++;
    }

    private void mark(long hash, int flag) {
        Bucket b = bucket((int)hash & mask);
        int slot = b.entry(hash >>> prefix, true);
        b.values[slot] = (short)(((b.values[slot] - 1) | flag) + 1);
    }

    int flags(long hash) {
        Bucket b = buckets[(int)hash & mask];
        if (b == null) return -1;
        int slot = b.entry(hash >>> prefix, false);
        return slot < 0 ? -1 : b.values[slot] - 1;
    }

    int k() { return k; }

    /** Yak's per-prefix Bloom filter uses 512-bit blocks and double hashing within a block. */
    private final class Bloom {
        final int perBucketBits, hashes;
        final long[][] words = new long[buckets.length][];

        Bloom(int exponent, int hashes) {
            this.perBucketBits = exponent - prefix;
            this.hashes = hashes;
            if (perBucketBits >= 37 || exponent > 55)
                throw new IllegalArgumentException("Requested Bloom filter exceeds native Java array capacity. Use count-original.");
            if (enabled() && (1L << (exponent - 3)) > Runtime.getRuntime().maxMemory())
                throw new IllegalArgumentException("Increase the Java heap for this Bloom filter or use count-original.");
        }

        // Upstream leaves the Bloom pointer null for a bucket smaller than one block.
        boolean enabled() { return perBucketBits >= 9; }

        boolean seen(long hash) {
            if (!enabled()) return true;
            int bucket = (int)hash & mask;
            if (words[bucket] == null) words[bucket] = new long[1 << (perBucketBits - 6)];
            long key = hash >>> prefix;
            int blockBits = perBucketBits - 9;
            int block = (int)(key & ((1L << blockBits) - 1));
            int bit = (int)(key >>> blockBits) & 511;
            int step = (int)(key >>> perBucketBits) & 511;
            if ((step & 31) == 0) step = (step + 1) & 511;
            boolean all = true;
            for (int i = 0; i < hashes; i++) {
                int word = (block << 3) | (bit >>> 6);
                long flag = 1L << (bit & 63);
                all &= (words[bucket][word] & flag) != 0;
                words[bucket][word] |= flag;
                bit = (bit + step) & 511;
            }
            return all;
        }
    }

    private void initialPass(Path reads, int exponent, int hashes) throws IOException {
        Bloom bloom = new Bloom(exponent, hashes);
        YakSequences.read(reads, (name, seq) -> YakKmers.scan(seq, k, (end, hash) -> {
            if (bloom.seen(hash)) increment(hash, true);
        }));
    }

    void count(Path reads, Path recount, int exponent, int hashes, Path database) throws IOException {
        initialPass(reads, exponent, hashes);
        boolean secondPass = exponent > 0;
        if (secondPass) {
            for (Bucket b : buckets) if (b != null) {
                for (int i = 0; i < b.values.length; i++) if (b.values[i] != 0) b.values[i] = 1;
            }
            YakSequences.read(recount == null ? reads : recount,
                    (name, seq) -> YakKmers.scan(seq, k, (end, hash) -> increment(hash, false)));
        }
        write(database, secondPass ? 2 : 1);
    }

    private static void littleInt(DataOutputStream out, int value) throws IOException {
        out.writeInt(Integer.reverseBytes(value));
    }

    private void write(Path path, int min) throws IOException {
        try (var out = new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(path, StandardOpenOption.CREATE_NEW)))) {
            out.write(new byte[]{'Y','A','K',2});
            littleInt(out, k);
            littleInt(out, prefix);
            littleInt(out, 10);
            for (Bucket b : buckets) {
                int kept = 0;
                if (b != null) for (short value : b.values) if (value > min) kept++;
                littleInt(out, b == null ? 0 : b.keys.length);
                littleInt(out, kept);
                if (b != null) for (int i = 0; i < b.values.length; i++) if (b.values[i] > min) {
                    long word = (b.keys[i] << 10) | (b.values[i] - 1);
                    out.writeLong(Long.reverseBytes(word));
                }
            }
        }
    }

    static HifiasmYak.Inspection inspect(Path file, HifiasmYak.EntryVisitor visitor) throws IOException {
        long bytes = Files.size(file);
        if (bytes < 16) throw new IOException("Truncated YAK2 header in " + file);
        try (var in = Files.newInputStream(file)) {
            return HifiasmYak.inspect(in, new HifiasmYak.Limits(bytes, Math.max(1, bytes / 8), 25000000), visitor);
        }
    }

    private static int[] header(Path path) throws IOException {
        try (var in = new DataInputStream(Files.newInputStream(path))) {
            if (in.readInt() != 0x59414b02) throw new IOException("Expected YAK2 database in " + path);
            int k = Integer.reverseBytes(in.readInt());
            int prefix = Integer.reverseBytes(in.readInt());
            if (k < 1 || k > 63 || prefix < 10 || prefix > 20 || Integer.reverseBytes(in.readInt()) != 10)
                throw new IOException("Unsupported k, prefix length or counter width in " + path);
            return new int[]{k, prefix};
        }
    }

    static YakDatabase parents(Path paternal, Path maternal, int min, int mid) throws IOException {
        int[] config = header(paternal);
        if (!Arrays.equals(config, header(maternal))) throw new IOException("Parental YAK2 k and prefix must agree");
        YakDatabase db = new YakDatabase(config[0], config[1]);
        db.loadParent(paternal, min, mid, 0);
        db.loadParent(maternal, min, mid, 2);
        return db;
    }

    private void loadParent(Path file, int min, int mid, int shift) throws IOException {
        inspect(file, (hash, count) -> {
            if (count >= mid) mark(hash, 2 << shift);
            else if (count >= min) mark(hash, 1 << shift);
        });
    }
}
