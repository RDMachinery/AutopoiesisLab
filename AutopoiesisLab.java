import javax.swing.*;
import javax.swing.border.EmptyBorder;
import javax.swing.plaf.basic.BasicSliderUI;
import java.awt.*;
import java.awt.event.*;
import java.awt.geom.*;
import java.util.*;
import java.util.List;
import java.util.function.*;
import java.util.stream.IntStream;

/**
 * Autopoiesis Lab: a cell that makes the membrane that makes the cell.
 *
 * After F. Varela, H. Maturana and R. Uribe, "Autopoiesis: the organization of living
 * systems, its characterization and a model" (BioSystems, 1974), with the chain-inhibition
 * rule that B. McMullin and F. Varela recovered in "Rediscovering Computational
 * Autopoiesis" (1997).
 *
 * Run:   java AutopoiesisLab.java          (Java 17 or later, no dependencies)
 * Check: java AutopoiesisLab.java --test   (conservation and bond checks, no window)
 */
public class AutopoiesisLab {

    // =====================================================================  THE CHEMISTRY

    /** What the chemistry is allowed to do, and how often it does it. */
    static final class Rules {
        double make = 1.0;        // catalyst: chance per step of trying to turn 2 substrate into 1 link
        double decay = 0.0001;    // chance per step that a link falls apart into 2 substrate
        double begin = 0.005;     // two free links bond
        double extend = 0.5;      // a free link joins the end of a chain
        double splice = 0.9;      // two chain ends join
        double permeate = 0.3;    // a bonded link takes in, or lets go of, one substrate
        double flex = 0;          // chance that a bonded link tries to shuffle sideways (not in the 1974 model)
        double substrateSpeed = 0.8, linkSpeed = 0.4, catalystSpeed = 0;
        boolean chainInhibition = true, catalystInhibition = true;
        double space = 0.15;      // fraction of the dish left empty at the start

        Rules copy() {
            Rules r = new Rules();
            r.make = make; r.decay = decay; r.begin = begin; r.extend = extend; r.splice = splice;
            r.permeate = permeate; r.flex = flex; r.substrateSpeed = substrateSpeed;
            r.linkSpeed = linkSpeed; r.catalystSpeed = catalystSpeed;
            r.chainInhibition = chainInhibition; r.catalystInhibition = catalystInhibition; r.space = space;
            return r;
        }
    }

    /** What we know about one catalyst and the membrane (if any) around it. */
    static final class Cell {
        int at;                   // where the catalyst is
        boolean sealed, everSealed;
        int room;                 // spaces enclosed, catalyst included
        int spare;                // free links floating inside, ready for repairs
        int membrane;             // links in the enclosing wall
        int originalsLeft, originals;
        long ruptures, repairs, brokenSince, sealedSteps, firstSealed = -1;
        Set<Long> founders = new HashSet<>();
        int[] inside = new int[0];
    }

    static final class Dish {
        static final byte SPACE = 0, SUBSTRATE = 1, LINK = 2, CATALYST = 3;
        /** Eight directions clockwise from east. Even = orthogonal, odd = diagonal. */
        static final int[] DX = {1, 1, 0, -1, -1, -1, 0, 1}, DY = {0, 1, 1, 1, 0, -1, -1, -1};

        final int w, h, n, floodLimit;
        final byte[] type;
        final boolean[] loaded;   // a bonded link can hold one substrate on its way through the wall
        final byte[] b1, b2;      // directions of a link's bonds, -1 for none; b1 fills first
        final long[] id;          // every link ever made has its own number
        final int[][] nb;         // nb[direction][cell]
        final Rules rules;
        final List<Cell> cells = new ArrayList<>();
        final SplittableRandom rng;
        long time, nextId = 1, made, decayed;
        private final int[] stamp, queue;
        private int stampNow;

        Dish(int w, int h, long seed, Rules rules) {
            this.w = w; this.h = h; n = w * h; this.rules = rules;
            floodLimit = Math.min(400, (int) (n * 0.28));
            type = new byte[n]; loaded = new boolean[n]; id = new long[n];
            b1 = new byte[n]; b2 = new byte[n];
            Arrays.fill(b1, (byte) -1); Arrays.fill(b2, (byte) -1);
            stamp = new int[n]; queue = new int[n + 1];
            rng = new SplittableRandom(seed);
            nb = new int[8][n];
            for (int d = 0; d < 8; d++)
                for (int i = 0; i < n; i++)
                    nb[d][i] = Math.floorMod(i / w + DY[d], h) * w + Math.floorMod(i % w + DX[d], w);
            for (int i = 0; i < n; i++) type[i] = rng.nextDouble() < rules.space ? SPACE : SUBSTRATE;
        }

        /** Put a catalyst down, optionally inside a ready-made octagonal membrane of 16 links. */
        void plant(int cx, int cy, boolean withMembrane) {
            type[cy * w + cx] = CATALYST;
            Cell c = new Cell();
            c.at = cy * w + cx;
            cells.add(c);
            if (withMembrane) {
                int i = Math.floorMod(cy - 3, h) * w + Math.floorMod(cx - 1, w);
                List<int[]> bonds = new ArrayList<>();
                for (int d = 0; d < 8; d++)
                    for (int k = 0; k < 2; k++) {
                        type[i] = LINK; id[i] = nextId++;
                        bonds.add(new int[]{i, d});
                        i = nb[d][i];
                    }
                for (int[] b : bonds) setBond(b[0], b[1]);
            }
            observe(c);
        }

        // ----- bonds

        boolean wall(int i) { return type[i] == LINK && b1[i] >= 0; }
        boolean hasBond(int i, int d) { return b1[i] == d || b2[i] == d; }
        int bonds(int i) { return (b1[i] >= 0 ? 1 : 0) + (b2[i] >= 0 ? 1 : 0); }

        void setBond(int i, int d) { addBond(i, d); addBond(nb[d][i], (d + 4) & 7); }
        private void addBond(int i, int d) { if (b1[i] < 0) b1[i] = (byte) d; else b2[i] = (byte) d; }
        private void dropBond(int i, int d) {
            if (b1[i] == d) { b1[i] = b2[i]; b2[i] = -1; } else if (b2[i] == d) b2[i] = -1;
        }
        void unbond(int i) {
            while (b1[i] >= 0) { int d = b1[i]; dropBond(nb[d][i], (d + 4) & 7); dropBond(i, d); }
        }

        /** Chains may turn a right angle but no sharper. */
        static boolean angleOk(int a, int b) { int d = Math.abs(a - b); return Math.min(d, 8 - d) >= 2; }

        boolean canBond(int i, int d) {
            int j = nb[d][i];
            if (type[j] != LINK || b2[i] >= 0 || b2[j] >= 0 || hasBond(i, d)) return false;
            if (b1[i] >= 0 && !angleOk(b1[i], d)) return false;
            if (b1[j] >= 0 && !angleOk(b1[j], (d + 4) & 7)) return false;
            if ((d & 1) == 1) {                                   // two diagonals must not cross
                int p = nb[(d + 7) & 7][i];
                if (type[p] == LINK && hasBond(p, (d + 2) & 7)) return false;
            }
            return true;
        }

        /** Links next to the catalyst do not bond, nor do free links beside the middle of a chain. */
        boolean inhibited(int i) {
            boolean free = rules.chainInhibition && b1[i] < 0;
            for (int d = 0; d < 8; d++) {
                int j = nb[d][i];
                if (rules.catalystInhibition && type[j] == CATALYST || free && type[j] == LINK && b2[j] >= 0) return true;
            }
            return false;
        }

        // ----- one step of time

        void step() {
            time++;
            for (int k = 0; k < n; k++) move(rng.nextInt(n));
            int k = 0;
            for (int i = 0; i < n && k < cells.size(); i++)
                if (type[i] == CATALYST) { k++; if (rng.nextDouble() < rules.make) produce(i); }
            int offset = rng.nextInt(n);
            for (int c = 0; c < n; c++) {
                int i = (c + offset) % n;
                if (type[i] != LINK) continue;
                if (rng.nextDouble() < rules.decay && decay(i)) continue;
                permeate(i);
                bond(i);
            }
            for (Cell c : cells) observe(c);
        }

        private double speed(byte t) {
            return t == LINK ? rules.linkSpeed : t == CATALYST ? rules.catalystSpeed : rules.substrateSpeed;
        }

        /** Particles swap places with a neighbour up, down, left or right; nothing swaps with the wall. */
        private void move(int i) {
            byte t = type[i];
            if (wall(i)) { if (rng.nextDouble() < rules.flex) flex(i); return; }
            if (t == SPACE) return;
            int j = nb[rng.nextInt(4) * 2][i];
            if (wall(j) || type[j] == t && t != LINK) return;
            if (rng.nextDouble() >= Math.min(speed(t), speed(type[j]))) return;
            byte u = type[j]; type[j] = t; type[i] = u;
            boolean l = loaded[i]; loaded[i] = loaded[j]; loaded[j] = l;
            long q = id[i]; id[i] = id[j]; id[j] = q;
            if (t == CATALYST) relocate(i, j); else if (u == CATALYST) relocate(j, i);
        }

        private void relocate(int from, int to) { for (Cell c : cells) if (c.at == from) { c.at = to; return; } }

        private static int directionOf(int dx, int dy) {
            for (int d = 0; d < 8; d++) if (DX[d] == dx && DY[d] == dy) return d;
            return -1;
        }

        /**
         * A bonded link may shuffle one place sideways if all its bonds survive. It may only trade
         * places with substrate or space, so links and catalysts can never leak out this way.
         */
        private void flex(int i) {
            int m = rng.nextInt(4) * 2, j = nb[m][i];
            if (type[j] != SUBSTRATE && type[j] != SPACE) return;
            int d1 = b1[i], d2 = b2[i];
            int e1 = directionOf(DX[d1] - DX[m], DY[d1] - DY[m]);
            int e2 = d2 < 0 ? -1 : directionOf(DX[d2] - DX[m], DY[d2] - DY[m]);
            if (e1 < 0 || d2 >= 0 && (e2 < 0 || !angleOk(e1, e2))) return;
            unbond(i);
            byte t = type[j];
            shift(i, j, t);
            boolean ok = canBond(j, e1);
            if (ok) { setBond(j, e1); if (d2 >= 0) { ok = canBond(j, e2); if (ok) setBond(j, e2); } }
            if (!ok) { unbond(j); shift(j, i, t); setBond(i, d1); if (d2 >= 0) setBond(i, d2); }
        }

        private void shift(int from, int to, byte displaced) {
            type[to] = LINK; id[to] = id[from]; loaded[to] = loaded[from];
            type[from] = displaced; id[from] = 0; loaded[from] = false;
        }

        /** 2 substrate -> 1 link + 1 space, beside the catalyst and always on its side of the wall. */
        private void produce(int k) {
            int d = rng.nextInt(4) * 2, a = nb[d][k], b = nb[(d + (rng.nextBoolean() ? 2 : 6)) & 7][a];
            if (type[a] != SUBSTRATE || type[b] != SUBSTRATE) return;
            type[a] = LINK; id[a] = nextId++; loaded[a] = false;
            type[b] = SPACE;
            made++;
        }

        /**
         * 1 link + 1 space -> 2 substrate, and its bonds go with it. The pieces go to the nearest space,
         * however crowded the link is, so that every link really does have the same life expectancy.
         */
        boolean decay(int i) {
            int need = loaded[i] ? 2 : 1, x = -1, y = -1;
            stampNow++;
            int a = 0, b = 0, o = rng.nextInt(8); queue[b++] = i; stamp[i] = stampNow;
            while (a < b && (x < 0 || need == 2 && y < 0)) {
                int c = queue[a++];
                if (type[c] == SPACE) { if (x < 0) x = c; else y = c; }
                for (int q = 0; q < 8; q++) { int j = nb[(q + o) & 7][c]; if (stamp[j] != stampNow) { stamp[j] = stampNow; queue[b++] = j; } }
            }
            if (x < 0 || need == 2 && y < 0) return false;
            fallApart(i, x, need == 2 ? y : -1);
            return true;
        }

        private void fallApart(int i, int x, int y) {
            unbond(i);
            type[i] = SUBSTRATE; type[x] = SUBSTRATE; if (y >= 0) type[y] = SUBSTRATE;
            loaded[i] = false; id[i] = 0; decayed++;
        }

        /** The knife: make a link fall apart now. */
        void cut(int i) { if (type[i] == LINK) decay(i); }

        /** Substrate crosses the wall by riding inside a bonded link. Nothing else can cross. */
        private void permeate(int i) {
            if (b1[i] < 0 && !loaded[i]) return;
            int j = nb[rng.nextInt(4) * 2][i];
            if (!loaded[i]) {
                if (type[j] == SUBSTRATE && rng.nextDouble() < rules.permeate) { type[j] = SPACE; loaded[i] = true; }
            } else if (type[j] == SPACE && rng.nextDouble() < rules.permeate) { type[j] = SUBSTRATE; loaded[i] = false; }
        }

        private void bond(int i) {
            if (b2[i] >= 0 || inhibited(i)) return;
            int o = rng.nextInt(8);
            for (int q = 0; q < 8; q++) {
                int d = (q + o) & 7;
                if (!canBond(i, d)) continue;
                int j = nb[d][i];
                if (inhibited(j)) continue;
                int ends = bonds(i) + bonds(j);
                double p = ends == 0 ? rules.begin : ends == 1 ? rules.extend : rules.splice;
                if (rng.nextDouble() < p) { setBond(i, d); if (b2[i] >= 0) return; }
            }
        }

        // ----- watching (none of this affects the chemistry)

        /**
         * Is the catalyst enclosed? Spread out from it through everything except the wall. If the
         * spread stops early the cell is sealed; if it runs away into the dish there is a hole.
         */
        private void observe(Cell c) {
            stampNow++;
            int a = 0, b = 0;
            queue[b++] = c.at; stamp[c.at] = stampNow;
            boolean leak = false;
            while (a < b && !leak) {
                int i = queue[a++];
                for (int d = 0; d < 8; d += 2) {
                    int j = nb[d][i];
                    if (stamp[j] == stampNow || wall(j)) continue;
                    stamp[j] = stampNow;
                    if (b >= floodLimit) { leak = true; break; }
                    queue[b++] = j;
                }
            }
            if (leak) {
                if (c.sealed) { c.ruptures++; c.brokenSince = time; }
                c.sealed = false;
                return;
            }
            if (c.everSealed && !c.sealed) c.repairs++;
            c.sealed = true; c.sealedSteps++;
            c.room = b; c.inside = Arrays.copyOf(queue, b);
            c.spare = 0; c.membrane = 0; c.originalsLeft = 0;
            boolean founding = !c.everSealed;
            for (int q = 0; q < b; q++) {
                int i = queue[q];
                if (type[i] == LINK) c.spare++;
                for (int d = 0; d < 8; d++) {
                    int j = nb[d][i];
                    if (stamp[j] == stampNow || !wall(j)) continue;
                    stamp[j] = stampNow;
                    c.membrane++;
                    if (founding) c.founders.add(id[j]); else if (c.founders.contains(id[j])) c.originalsLeft++;
                }
            }
            if (founding) { c.everSealed = true; c.firstSealed = time; c.originals = c.originalsLeft = c.founders.size(); }
        }

        /** Substrate locked up in every form. Nothing in the chemistry may change this number. */
        int matter() {
            int s = 0;
            for (int i = 0; i < n; i++) s += type[i] == SUBSTRATE ? 1 : type[i] == LINK ? (loaded[i] ? 3 : 2) : 0;
            return s;
        }
        int links() { int s = 0; for (byte t : type) if (t == LINK) s++; return s; }

        /** Every bond is mutual, joins two links, turns no corner sharper than 90 degrees, crosses nothing. */
        boolean bondsSound() {
            for (int i = 0; i < n; i++) {
                if (type[i] != LINK) { if (b1[i] >= 0 || b2[i] >= 0 || loaded[i]) return false; continue; }
                if (b1[i] >= 0 && b2[i] >= 0 && !angleOk(b1[i], b2[i])) return false;
                for (int d : new int[]{b1[i], b2[i]}) {
                    if (d < 0) continue;
                    int j = nb[d][i];
                    if (type[j] != LINK || !hasBond(j, (d + 4) & 7)) return false;
                    if ((d & 1) == 1) { int p = nb[(d + 7) & 7][i]; if (type[p] == LINK && hasBond(p, (d + 2) & 7)) return false; }
                }
            }
            return true;
        }
    }

    // =====================================================================  STARTING POINTS

    enum Start {
        PLANTED("Planted cell", "A catalyst inside a ready-made ring of 16 links. Watch how long it can keep itself going."),
        SCRATCH("From scratch", "One catalyst in plain substrate. Any membrane you see, it made."),
        FLEXIBLE("Flexible membrane", "From scratch, but the wall can wriggle. Cells close sooner, grow larger and leak more often."),
        COLONY("Six catalysts", "Six catalysts sharing a wide dish, competing for the same substrate."),
        CRYSTAL("Ring that never decays", "Links last for ever. The ring persists perfectly, and never renews anything.");
        final String title, blurb;
        Start(String t, String b) { title = t; blurb = b; }

        void adjust(Rules r) {
            r.flex = this == FLEXIBLE ? 0.3 : 0;
            r.decay = this == CRYSTAL ? 0 : 0.0001;
            r.make = 1; r.chainInhibition = r.catalystInhibition = true;
        }
        Dish open(long seed, Rules r) {
            if (this == COLONY) {
                Dish d = new Dish(66, 44, seed, r);
                for (int k = 0; k < 6; k++) d.plant(11 + 22 * (k % 3), 11 + 22 * (k / 3), false);
                return d;
            }
            Dish d = new Dish(30, 30, seed, r);
            d.plant(15, 15, this == PLANTED || this == CRYSTAL);
            return d;
        }
    }

    // =====================================================================  THE EXPERIMENT

    /** Six versions of the same planted cell; only the named thing differs. */
    enum Trial {
        FULL("Full chemistry", "everything switched on"),
        NO_INHIBITION("No chain inhibition", "the rule missing in 1974"),
        NO_INHIBITION_AT_ALL("No inhibition at all", "links bond beside the catalyst too"),
        FLEXIBLE("Flexible membrane", "bonded links can shuffle"),
        POISONED("Poisoned catalyst", "no new links are ever made"),
        CRYSTAL("No decay", "links last for ever");
        final String title, note;
        Trial(String t, String n) { title = t; note = n; }
        Rules rules() {
            Rules r = new Rules();
            switch (this) {
                case NO_INHIBITION -> r.chainInhibition = false;
                case NO_INHIBITION_AT_ALL -> r.chainInhibition = r.catalystInhibition = false;
                case FLEXIBLE -> r.flex = 0.3;
                case POISONED -> r.make = 0;
                case CRYSTAL -> r.decay = 0;
                default -> { }
            }
            return r;
        }
    }

    /** Averages over many dishes. */
    static final class Result {
        double sealed, sealedLate, room, spare, renewed, repairs;
        int runs;
        static final int COLS = 6;
        double get(int c) { return switch (c) { case 0 -> sealed; case 1 -> sealedLate; case 2 -> renewed; case 3 -> repairs; case 4 -> room; default -> spare; }; }
    }

    static double[] runOne(Trial t, long seed, int steps, BooleanSupplier stop) {
        Dish d = new Dish(30, 30, seed, t.rules());
        d.plant(15, 15, true);
        Cell c = d.cells.get(0);
        double sealed = 0, late = 0, room = 0, spare = 0;
        for (int s = 0; s < steps; s++) {
            if ((s & 255) == 0 && stop.getAsBoolean()) return null;
            d.step();
            if (c.sealed) { sealed++; room += c.room; spare += c.spare; if (s >= steps * 3 / 4) late++; }
        }
        // fraction of the founding membrane that had been replaced when the cell was last whole
        double renewed = c.originals == 0 ? 0 : 1 - c.originalsLeft / (double) c.originals;
        return new double[]{sealed / steps, late / (steps - steps * 3 / 4), sealed == 0 ? 0 : room / sealed,
                sealed == 0 ? 0 : spare / sealed, renewed, c.repairs};
    }

    static Result runTrial(Trial t, int runs, int steps, BooleanSupplier stop, Runnable tick) {
        Result r = new Result();
        IntStream.rangeClosed(1, runs).parallel().mapToObj(s -> { double[] v = runOne(t, s, steps, stop); tick.run(); return v; })
                .filter(Objects::nonNull).toList().forEach(v -> {
                    r.runs++; r.sealed += v[0]; r.sealedLate += v[1]; r.room += v[2]; r.spare += v[3]; r.renewed += v[4]; r.repairs += v[5];
                });
        double k = Math.max(1, r.runs);
        r.sealed /= k; r.sealedLate /= k; r.room /= k; r.spare /= k; r.renewed /= k; r.repairs /= k;
        return r;
    }

    // =====================================================================  LOOKS

    static final Color BG = new Color(0x11181C), PANEL = new Color(0x19232A), EDGE = new Color(0x2B3942),
            TEXT = new Color(0xE4EBEA), DIM = new Color(0x97A8AD), AMBER = new Color(0xF2B24C), TEAL = new Color(0x4CC9B0),
            CORAL = new Color(0xF0705A), MOTE = new Color(0x46606B), CAT = new Color(0xFFF4D6);
    static final Font BODY = new Font(Font.SANS_SERIF, Font.PLAIN, 13), SMALL = BODY.deriveFont(12f),
            BOLD = BODY.deriveFont(Font.BOLD), HEAD = BODY.deriveFont(Font.BOLD, 15f);

    static void smooth(Graphics2D g) {
        g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
        g.setRenderingHint(RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_ON);
        g.setRenderingHint(RenderingHints.KEY_STROKE_CONTROL, RenderingHints.VALUE_STROKE_PURE);
    }

    /** A flat button that looks the same on every platform. */
    static final class Btn extends JButton {
        boolean on;
        Btn(String t, Runnable r) {
            super(t);
            setFont(BODY); setForeground(TEXT); setContentAreaFilled(false); setBorder(new EmptyBorder(7, 12, 7, 12));
            setFocusPainted(false); setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
            addActionListener(e -> r.run());
        }
        void on(boolean b) { on = b; repaint(); }
        @Override protected void paintComponent(Graphics g0) {
            Graphics2D g = (Graphics2D) g0.create(); smooth(g);
            Color c = on ? new Color(0x275A55) : getModel().isRollover() ? new Color(0x30414B) : new Color(0x24323A);
            g.setColor(getModel().isPressed() ? c.darker() : c);
            g.fillRoundRect(0, 0, getWidth(), getHeight(), 8, 8);
            if (isFocusOwner()) { g.setColor(TEAL); g.drawRoundRect(0, 0, getWidth() - 1, getHeight() - 1, 8, 8); }
            g.dispose();
            super.paintComponent(g0);
        }
    }

    static JCheckBox check(String text, boolean on, Consumer<Boolean> f) {
        JCheckBox b = new JCheckBox(text, on);
        b.setFont(BODY); b.setForeground(TEXT); b.setOpaque(false); b.setFocusPainted(false); b.setBorder(new EmptyBorder(3, 0, 3, 0));
        b.setIconTextGap(8);
        b.setIcon(new Icon() {
            public int getIconWidth() { return 16; }
            public int getIconHeight() { return 16; }
            public void paintIcon(Component c, Graphics g0, int x, int y) {
                Graphics2D g = (Graphics2D) g0.create(); smooth(g); g.translate(x, y);
                boolean s = ((JCheckBox) c).isSelected();
                g.setColor(s ? TEAL : new Color(0x24323A)); g.fillRoundRect(0, 0, 15, 15, 5, 5);
                g.setColor(s ? TEAL : MOTE); g.drawRoundRect(0, 0, 15, 15, 5, 5);
                if (s) { g.setColor(BG); g.setStroke(new BasicStroke(2f, 1, 1)); g.drawPolyline(new int[]{4, 7, 12}, new int[]{8, 11, 5}, 3); }
                g.dispose();
            }
        });
        b.addActionListener(e -> f.accept(b.isSelected()));
        return b;
    }

    static JSlider slider(int max, int value, IntConsumer f) {
        JSlider s = new JSlider(0, max, value);
        s.setOpaque(false);
        s.setUI(new BasicSliderUI(s) {
            @Override public void paintTrack(Graphics g0) {
                Graphics2D g = (Graphics2D) g0; smooth(g);
                int y = trackRect.y + trackRect.height / 2, x = thumbRect.x + thumbRect.width / 2;
                g.setColor(EDGE); g.fillRoundRect(trackRect.x, y - 2, trackRect.width, 4, 4, 4);
                g.setColor(TEAL); g.fillRoundRect(trackRect.x, y - 2, x - trackRect.x, 4, 4, 4);
            }
            @Override public void paintThumb(Graphics g0) {
                Graphics2D g = (Graphics2D) g0; smooth(g); g.setColor(TEXT);
                g.fillOval(thumbRect.x + thumbRect.width / 2 - 6, thumbRect.y + thumbRect.height / 2 - 6, 12, 12);
            }
            @Override public void paintFocus(Graphics g) { }
        });
        s.addChangeListener(e -> f.accept(s.getValue()));
        return s;
    }

    static JLabel label(String t, Font f, Color c) { JLabel l = new JLabel(t); l.setFont(f); l.setForeground(c); return l; }

    // =====================================================================  THE DISH, DRAWN

    static final class DishView extends JComponent {
        final Lab lab;
        boolean paper;
        DishView(Lab lab) {
            this.lab = lab;
            setPreferredSize(new Dimension(640, 600));
            MouseAdapter m = new MouseAdapter() {
                @Override public void mousePressed(MouseEvent e) { cut(e); }
                @Override public void mouseDragged(MouseEvent e) { cut(e); }
            };
            addMouseListener(m); addMouseMotionListener(m);
            setCursor(Cursor.getPredefinedCursor(Cursor.CROSSHAIR_CURSOR));
        }
        double scale() { return Math.min((getWidth() - 16) / (double) lab.dish.w, (getHeight() - 16) / (double) lab.dish.h); }

        void cut(MouseEvent e) {
            Dish d = lab.dish; double s = scale();
            int x = (int) Math.floor((e.getX() - (getWidth() - s * d.w) / 2) / s), y = (int) Math.floor((e.getY() - (getHeight() - s * d.h) / 2) / s);
            if (x < 0 || y < 0 || x >= d.w || y >= d.h) return;
            int i = y * d.w + x;
            d.cut(i);
            for (int k = 0; k < 8; k += 2) d.cut(d.nb[k][i]);
            repaint();
        }

        @Override protected void paintComponent(Graphics g0) {
            Graphics2D g = (Graphics2D) g0.create(); smooth(g);
            Dish d = lab.dish; double s = scale();
            g.setColor(BG); g.fillRect(0, 0, getWidth(), getHeight());
            g.translate((getWidth() - s * d.w) / 2, (getHeight() - s * d.h) / 2);
            Shape edge = new RoundRectangle2D.Double(-4, -4, s * d.w + 8, s * d.h + 8, 14, 14);
            g.setColor(paper ? new Color(0xF6F3EA) : new Color(0x0B1114)); g.fill(edge);
            g.setColor(EDGE); g.draw(edge);
            g.clip(new Rectangle2D.Double(0, 0, s * d.w, s * d.h));

            for (Cell c : d.cells) {
                if (!c.sealed) continue;
                g.setColor(paper ? new Color(0xE6E0CC) : new Color(0x17363A));
                for (int i : c.inside) g.fill(new Rectangle2D.Double(i % d.w * s - .4, i / d.w * s - .4, s + .8, s + .8));
            }
            if (paper) paintPaper(g, d, s); else paintMicroscope(g, d, s);
            g.dispose();
        }

        private boolean founder(Dish d, int i) { for (Cell c : d.cells) if (c.founders.contains(d.id[i])) return true; return false; }

        private void paintMicroscope(Graphics2D g, Dish d, double s) {
            Stroke chain = new BasicStroke((float) (s * .36), BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND);
            for (int i = 0; i < d.n; i++) {
                double x = (i % d.w + .5) * s, y = (i / d.w + .5) * s;
                switch (d.type[i]) {
                    case Dish.SUBSTRATE -> { g.setColor(MOTE); dot(g, x, y, s * .12); }
                    case Dish.LINK -> {
                        g.setColor(founder(d, i) ? AMBER : TEAL);
                        if (d.wall(i)) {
                            g.setStroke(chain); half(g, d, i, x, y, s); dot(g, x, y, s * .28);
                            if (d.loaded[i]) { g.setColor(BG); dot(g, x, y, s * .12); }
                        } else { g.setStroke(new BasicStroke((float) (s * .1))); ring(g, x, y, s * .24); }
                    }
                    case Dish.CATALYST -> {
                        g.setPaint(new RadialGradientPaint(new Point2D.Double(x, y), (float) (s * 1.5), new float[]{0, 1},
                                new Color[]{new Color(255, 220, 140, lab.rules.make > 0 ? 130 : 20), new Color(255, 220, 140, 0)}));
                        dot(g, x, y, s * 1.5);
                        g.setColor(lab.rules.make > 0 ? CAT : DIM); star(g, x, y, s * .48);
                    }
                    default -> { }
                }
            }
        }

        /** Circles, squared circles and an asterisk, the way the 1974 figures were drawn. */
        private void paintPaper(Graphics2D g, Dish d, double s) {
            Color ink = new Color(0x26241F);
            for (int i = 0; i < d.n; i++) {
                double x = (i % d.w + .5) * s, y = (i / d.w + .5) * s;
                g.setColor(ink); g.setStroke(new BasicStroke((float) Math.max(1, s * .06)));
                switch (d.type[i]) {
                    case Dish.SUBSTRATE -> ring(g, x, y, s * .15);
                    case Dish.LINK -> {
                        if (d.wall(i)) { g.setStroke(new BasicStroke((float) (s * .13))); half(g, d, i, x, y, s); g.setStroke(new BasicStroke((float) Math.max(1, s * .06))); }
                        Shape box = new Rectangle2D.Double(x - s * .28, y - s * .28, s * .56, s * .56);
                        g.setColor(new Color(0xF6F3EA)); g.fill(box); g.setColor(ink); g.draw(box);
                        if (d.loaded[i]) dot(g, x, y, s * .15); else ring(g, x, y, s * .15);
                    }
                    case Dish.CATALYST -> {
                        g.setStroke(new BasicStroke((float) (s * .1), BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
                        for (int k = 0; k < 3; k++) { double a = Math.PI * (k / 3.0 + .5), r = s * .4; g.draw(new Line2D.Double(x - r * Math.cos(a), y - r * Math.sin(a), x + r * Math.cos(a), y + r * Math.sin(a))); }
                    }
                    default -> { }
                }
            }
        }
        /** Each link draws its half of each bond, so bonds that wrap round the edges look right. */
        private void half(Graphics2D g, Dish d, int i, double x, double y, double s) {
            for (int b : new int[]{d.b1[i], d.b2[i]}) if (b >= 0) g.draw(new Line2D.Double(x, y, x + Dish.DX[b] * s / 2, y + Dish.DY[b] * s / 2));
        }
        static void dot(Graphics2D g, double x, double y, double r) { g.fill(new Ellipse2D.Double(x - r, y - r, 2 * r, 2 * r)); }
        static void ring(Graphics2D g, double x, double y, double r) { g.draw(new Ellipse2D.Double(x - r, y - r, 2 * r, 2 * r)); }
        static void star(Graphics2D g, double x, double y, double r) {
            Path2D p = new Path2D.Double();
            for (int k = 0; k < 16; k++) { double a = k * Math.PI / 8, q = k % 2 == 0 ? r : r * .5; if (k == 0) p.moveTo(x + q, y); else p.lineTo(x + q * Math.cos(a), y + q * Math.sin(a)); }
            p.closePath(); g.fill(p);
        }
    }

    // =====================================================================  THE HISTORY STRIP

    /** Sealed or broken over time, and how much of the first membrane is left. */
    static final class History extends JComponent {
        final List<float[]> data = new ArrayList<>();   // {fraction of steps sealed, originals left, or -1 before first sealing}
        long every = 20, acc, sealedAcc;
        History() { setPreferredSize(new Dimension(600, 118)); }
        void clear() { data.clear(); every = 20; acc = sealedAcc = 0; repaint(); }
        void add(Dish d) {
            Cell c = d.cells.get(0);
            acc++; if (c.sealed) sealedAcc++;
            if (acc < every) return;
            data.add(new float[]{sealedAcc / (float) acc, c.everSealed ? c.originalsLeft / (float) Math.max(1, c.originals) : -1});
            acc = sealedAcc = 0;
            if (data.size() >= 1200) {                                  // halve the detail, keep the whole life in view
                List<float[]> half = new ArrayList<>();
                for (int i = 0; i + 1 < data.size(); i += 2) half.add(new float[]{(data.get(i)[0] + data.get(i + 1)[0]) / 2, data.get(i + 1)[1]});
                data.clear(); data.addAll(half); every *= 2;
            }
        }
        @Override protected void paintComponent(Graphics g0) {
            Graphics2D g = (Graphics2D) g0.create(); smooth(g);
            int W = getWidth(), H = getHeight(), l = 12, r = W - 12, top = 26, mid = H - 26;
            g.setColor(PANEL); g.fillRoundRect(0, 0, W, H, 12, 12);
            g.setFont(SMALL); g.setColor(DIM); g.drawString("Share of the first membrane still in place", l, 17);
            g.setColor(EDGE); g.drawLine(l, mid - 5, r, mid - 5);
            int n = data.size(); double dx = (r - l) / (double) Math.max(300, n);
            Path2D line = new Path2D.Double(); boolean pen = false;
            for (int i = 0; i < n; i++) {
                float[] v = data.get(i); double x = l + i * dx;
                float a = v[0];
                g.setColor(new Color((int) (CORAL.getRed() * (1 - a) + TEAL.getRed() * a), (int) (CORAL.getGreen() * (1 - a) + TEAL.getGreen() * a), (int) (CORAL.getBlue() * (1 - a) + TEAL.getBlue() * a)));
                g.fill(new Rectangle2D.Double(x, mid, dx + .6, 7));
                if (v[1] >= 0) { double y = mid - 6 - v[1] * (mid - 6 - top); if (pen) line.lineTo(x, y); else { line.moveTo(x, y); pen = true; } }
            }
            if (pen) { g.setColor(AMBER); g.setStroke(new BasicStroke(2f)); g.draw(line); }
            int y = H - 6;
            g.setColor(TEAL); g.fillRect(l, y - 8, 9, 9); g.setColor(DIM); g.drawString("sealed", l + 14, y);
            g.setColor(CORAL); g.fillRect(l + 66, y - 8, 9, 9); g.setColor(DIM); g.drawString("broken open", l + 80, y);
            String t = String.format("%,d steps", n * every); g.drawString(t, r - g.getFontMetrics().stringWidth(t), y);
            g.dispose();
        }
    }

    // =====================================================================  THE WINDOW

    static final class Lab extends JPanel {
        Rules rules = new Rules();
        Start start = Start.PLANTED;
        long seed = 31;           // an obliging one: it renews its whole membrane within about 13,000 steps
        Dish dish = start.open(seed, rules);
        final DishView view = new DishView(this);
        final History history = new History();
        final JLabel state = label("", HEAD, TEXT), blurb = label("", SMALL, DIM);
        final JLabel[] facts = new JLabel[7];
        final JTextField seedBox = new JTextField("31", 6);
        final Map<Start, Btn> startButtons = new EnumMap<>(Start.class);
        Btn play, poison;
        JCheckBox inhibition, catInhibition;
        JSlider decay, flex;
        boolean running = true;
        double speed = 20, owed;

        Lab() {
            super(new BorderLayout(12, 12));
            setBackground(BG); setBorder(new EmptyBorder(12, 12, 12, 12));
            JPanel left = new JPanel(new BorderLayout(0, 10)); left.setOpaque(false);
            left.add(view, BorderLayout.CENTER); left.add(history, BorderLayout.SOUTH);
            add(left, BorderLayout.CENTER); add(controls(), BorderLayout.EAST);
            choose(Start.PLANTED);
            javax.swing.Timer t = new javax.swing.Timer(33, e -> tick());
            t.start();
        }

        void tick() {
            if (running && isShowing()) {
                owed += speed;
                long until = System.nanoTime() + 26_000_000L;      // never let the simulation freeze the window
                while (owed >= 1 && System.nanoTime() < until) { stepOnce(); owed--; }
                if (owed > speed) owed = 0;
                refresh();
            }
        }
        void stepOnce() { dish.step(); history.add(dish); }

        void choose(Start s) {
            start = s;
            rules = new Rules(); s.adjust(rules);
            startButtons.forEach((k, b) -> b.on(k == s));
            blurb.setText("<html><div style='width:215px'>" + s.blurb + "</div></html>");
            inhibition.setSelected(true); catInhibition.setSelected(true);
            decay.setValue(decayToSlider(rules.decay)); flex.setValue((int) Math.round(rules.flex * 100));
            poison.on(false); poison.setText("Poison the catalyst");
            restart();
        }
        void restart() {
            try { seed = Long.parseLong(seedBox.getText().trim()); } catch (NumberFormatException e) { seedBox.setText("" + seed); }
            dish = start.open(seed, rules); history.clear(); owed = 0; refresh();
        }

        // decay slider: 0 = never, then 0.00005 up to 0.005 on a log scale
        static double sliderToDecay(int v) {
            if (v == 0) return 0;
            double life = 1 / (0.00005 * Math.pow(100, (v - 1) / 99.0)), unit = Math.pow(10, Math.floor(Math.log10(life)) - 1);
            return 1 / (Math.round(life / unit) * unit);        // a round number of steps, so runs repeat exactly
        }
        static int decayToSlider(double p) { return p <= 0 ? 0 : (int) Math.round(1 + 99 * Math.log(p / 0.00005) / Math.log(100)); }

        JComponent controls() {
            JPanel p = new JPanel(); p.setLayout(new BoxLayout(p, BoxLayout.Y_AXIS));
            p.setBackground(PANEL); p.setBorder(new EmptyBorder(14, 16, 14, 16));
            Consumer<JComponent> add = c -> { c.setAlignmentX(0); p.add(c); };
            IntConsumer gap = h -> p.add(Box.createVerticalStrut(h));

            add.accept(state); gap.accept(6);
            JPanel f = new JPanel(new GridLayout(0, 2, 6, 3)); f.setOpaque(false);
            String[] names = {"Time", "Room inside", "Spare links inside", "First membrane left", "Ruptures", "Repairs", "Links made / decayed"};
            for (int i = 0; i < names.length; i++) { f.add(label(names[i], SMALL, DIM)); f.add(facts[i] = label("", SMALL, TEXT)); }
            f.setMaximumSize(new Dimension(300, 150)); add.accept(f); gap.accept(12);

            JPanel run = row(play = new Btn("Pause", () -> { running = !running; play.setText(running ? "Pause" : "Run"); }),
                    new Btn("Step", () -> { running = false; play.setText("Run"); stepOnce(); refresh(); }), new Btn("Restart", this::restart));
            add.accept(run); gap.accept(6);
            seedBox.setFont(BODY); seedBox.setBackground(BG); seedBox.setForeground(TEXT); seedBox.setCaretColor(TEXT);
            seedBox.setBorder(BorderFactory.createCompoundBorder(BorderFactory.createLineBorder(EDGE), new EmptyBorder(5, 7, 5, 7)));
            seedBox.addActionListener(e -> restart());
            add.accept(row(label("Seed", BODY, DIM), seedBox, new Btn("Next seed", () -> { seedBox.setText("" + (seed + 1)); restart(); })));
            gap.accept(6);
            JLabel sp = label("", SMALL, DIM); add.accept(sp);
            JSlider speedS = slider(100, 43, v -> { speed = Math.pow(10, v / 100.0 * 3) ; sp.setText(String.format("Speed: up to %,d steps a second", Math.round(speed * 30))); });
            speed = Math.pow(10, .43 * 3); sp.setText(String.format("Speed: up to %,d steps a second", Math.round(speed * 30)));
            add.accept(speedS); gap.accept(10);

            add.accept(label("Start with", BOLD, TEXT)); gap.accept(5);
            for (Start s : Start.values()) {
                Btn b = new Btn(s.title, () -> choose(s)); b.setHorizontalAlignment(SwingConstants.LEFT);
                b.setMaximumSize(new Dimension(300, 30)); startButtons.put(s, b); add.accept(b); gap.accept(4);
            }
            add.accept(blurb); gap.accept(12);

            add.accept(label("Interfere", BOLD, TEXT)); gap.accept(4);
            add.accept(label("Drag across the membrane to cut it.", SMALL, DIM)); gap.accept(5);
            poison = new Btn("Poison the catalyst", () -> {
                rules.make = rules.make > 0 ? 0 : 1; poison.on(rules.make == 0);
                poison.setText(rules.make > 0 ? "Poison the catalyst" : "Revive the catalyst"); view.repaint();
            });
            add.accept(poison); gap.accept(6);
            add.accept(inhibition = check("Chain inhibition (the missing rule)", true, b -> rules.chainInhibition = b));
            add.accept(catInhibition = check("No bonding beside the catalyst", true, b -> rules.catalystInhibition = b));
            JLabel dl = label("", SMALL, DIM), fl = label("Membrane is rigid", SMALL, DIM);
            add.accept(dl);
            add.accept(decay = slider(100, 0, v -> { rules.decay = sliderToDecay(v); dl.setText(v == 0 ? "Links never decay" : String.format("A link lasts about %,d steps", Math.round(1 / rules.decay))); }));
            add.accept(fl);
            add.accept(flex = slider(100, 0, v -> { rules.flex = v / 100.0; fl.setText(v == 0 ? "Membrane is rigid" : "Membrane flexibility: " + v + "%"); }));
            gap.accept(6);
            add.accept(check("Draw it the 1974 way", false, b -> { view.paper = b; view.repaint(); }));

            JScrollPane sc = new JScrollPane(p, JScrollPane.VERTICAL_SCROLLBAR_AS_NEEDED, JScrollPane.HORIZONTAL_SCROLLBAR_NEVER);
            sc.setBorder(null); sc.setPreferredSize(new Dimension(322, 700)); sc.getVerticalScrollBar().setUnitIncrement(14);
            sc.getViewport().setBackground(PANEL);
            return sc;
        }
        static JPanel row(JComponent... cs) {
            JPanel r = new JPanel(new FlowLayout(FlowLayout.LEFT, 0, 0)); r.setOpaque(false);
            for (JComponent c : cs) { r.add(c); r.add(Box.createHorizontalStrut(6)); }
            r.setMaximumSize(new Dimension(300, 34)); return r;
        }

        void refresh() {
            Cell c = dish.cells.get(0);
            long broken = dish.time - c.brokenSince;
            if (dish.cells.size() > 1) {
                long whole = dish.cells.stream().filter(x -> x.sealed).count();
                state.setText(whole + " of " + dish.cells.size() + " cells sealed"); state.setForeground(whole > 0 ? TEAL : TEXT);
            } else if (c.sealed) { state.setText("Sealed"); state.setForeground(TEAL); }
            else if (!c.everSealed) { state.setText("No membrane yet"); state.setForeground(TEXT); }
            else if (broken < 3000) { state.setText("Broken open"); state.setForeground(CORAL); }
            else { state.setText("Open for a long time"); state.setForeground(CORAL); }
            long rup = 0, rep = 0; for (Cell x : dish.cells) { rup += x.ruptures; rep += x.repairs; }
            boolean many = dish.cells.size() > 1;
            String[] v = {String.format("%,d", dish.time), !many && c.sealed ? c.room + " spaces" : "–", !many && c.sealed ? "" + c.spare : "–",
                    many || !c.everSealed ? "–" : c.originalsLeft + " of " + c.originals, String.format("%,d", rup), String.format("%,d", rep),
                    String.format("%,d / %,d", dish.made, dish.decayed)};
            for (int i = 0; i < v.length; i++) facts[i].setText(v[i]);
            history.setVisible(!many);
            view.repaint(); history.repaint();
        }
    }

    // =====================================================================  THE EXPERIMENT TAB

    static final class ExperimentPanel extends JPanel {
        final Map<Trial, Result> results = Collections.synchronizedMap(new EnumMap<>(Trial.class));
        final JLabel status = label("Each row is the same planted cell, grown from the same seeds, with one thing changed.", BODY, DIM);
        final JComponent table = new JComponent() { @Override protected void paintComponent(Graphics g) { paintTable((Graphics2D) g); } };
        volatile boolean stop; boolean busy; Btn go; int runs = 16, steps = 30000;
        final Btn[] sizes = new Btn[3];

        ExperimentPanel() {
            super(new BorderLayout(0, 14));
            setBackground(BG); setBorder(new EmptyBorder(18, 20, 18, 20));
            JPanel top = new JPanel(); top.setOpaque(false); top.setLayout(new BoxLayout(top, BoxLayout.Y_AXIS));
            JLabel h = label("What does the cell need in order to keep itself going?", HEAD.deriveFont(18f), TEXT);
            go = new Btn("Run the experiment", this::toggle);
            JPanel r = Lab.row(go, sizes[0] = new Btn("8 dishes", () -> size(0)), sizes[1] = new Btn("16 dishes", () -> size(1)), sizes[2] = new Btn("40 dishes", () -> size(2)));
            r.setMaximumSize(new Dimension(700, 36)); size(1);
            for (JComponent c : new JComponent[]{h, status, r}) { c.setAlignmentX(0); top.add(c); top.add(Box.createVerticalStrut(8)); }
            add(top, BorderLayout.NORTH); add(table, BorderLayout.CENTER);
        }
        void size(int k) { runs = new int[]{8, 16, 40}[k]; for (int i = 0; i < 3; i++) sizes[i].on(i == k); }

        void toggle() {
            if (busy) { stop = true; return; }
            busy = true; stop = false; results.clear(); go.setText("Stop");
            int n = runs, total = n * Trial.values().length; int[] done = {0};
            new SwingWorker<Void, Void>() {
                @Override protected Void doInBackground() {
                    for (Trial t : Trial.values()) {
                        Result r = runTrial(t, n, steps, () -> stop, () -> SwingUtilities.invokeLater(() -> { if (!stop) status.setText("Dish " + (++done[0]) + " of " + total); }));
                        if (stop) break;
                        results.put(t, r); SwingUtilities.invokeLater(table::repaint);
                    }
                    return null;
                }
                @Override protected void done() {
                    busy = false; go.setText("Run the experiment");
                    status.setText(stop ? "Stopped." : String.format("Averages over %d dishes of %,d steps each. Seeds 1 to %d, so you will get the same numbers every time.", n, steps, n));
                    table.repaint();
                }
            }.execute();
        }

        void paintTable(Graphics2D g) {
            smooth(g);
            int W = table.getWidth(), x0 = 225; String[] heads = {"Time sealed", "Sealed in last quarter", "Membrane renewed", "Repairs", "Room inside", "Spare links"};
            double cw = (W - x0) / (double) heads.length; int rowH = 54;
            g.setFont(SMALL); g.setColor(DIM);
            for (int c = 0; c < heads.length; c++) g.drawString(heads[c], (float) (x0 + c * cw), 14);
            int y = 28;
            for (Trial t : Trial.values()) {
                g.setColor(PANEL); g.fillRoundRect(0, y, W, rowH - 8, 10, 10);
                g.setFont(BOLD); g.setColor(TEXT); g.drawString(t.title, 12, y + 21);
                g.setFont(SMALL.deriveFont(11f)); g.setColor(DIM); 
                drawFit(g, t.note, 12, y + 38, x0 - 20);
                Result r = results.get(t);
                for (int c = 0; c < heads.length; c++) {
                    float x = (float) (x0 + c * cw); g.setFont(BOLD); g.setColor(r == null ? DIM : TEXT);
                    boolean pct = c < 3; double v = r == null ? 0 : r.get(c);
                    g.drawString(r == null ? "–" : pct ? Math.round(v * 100) + "%" : String.format("%.1f", v), x, y + 21);
                    if (pct) { double bw = cw - 24; g.setColor(EDGE); g.fill(new RoundRectangle2D.Double(x, y + 30, bw, 6, 6, 6)); g.setColor(c == 2 ? AMBER : TEAL); if (v > 0.004) g.fill(new RoundRectangle2D.Double(x, y + 30, bw * v, 6, 6, 6)); }
                }
                y += rowH;
            }
            y += 16; g.setFont(BODY);
            String[] notes = {
                "Time sealed: how much of the run the catalyst spent fully enclosed. By itself this proves little, since a dead ring can score 100%.",
                "Membrane renewed: how much of the original wall had been replaced when the cell was last whole.",
                "Self-maintenance needs both columns to be high: the cell is still there, and almost nothing it started with is.",
                "Room inside: spaces enclosed, catalyst included. Near 1, the catalyst has been walled in with nothing: a tomb, not a cell."};
            for (String s : notes) { g.setColor(DIM); y = drawWrapped(g, s, 2, y, W - 4) + 6; }
        }
        static void drawFit(Graphics2D g, String s, int x, int y, int w) { while (g.getFontMetrics().stringWidth(s) > w && s.length() > 4) s = s.substring(0, s.length() - 2).stripTrailing() + "…"; g.drawString(s, x, y); }
        static int drawWrapped(Graphics2D g, String s, int x, int y, int w) {
            StringBuilder line = new StringBuilder();
            for (String word : s.split(" ")) {
                if (g.getFontMetrics().stringWidth(line + word) > w) { g.drawString(line.toString(), x, y); y += 18; line.setLength(0); }
                line.append(word).append(' ');
            }
            g.drawString(line.toString(), x, y); return y + 18;
        }
    }

    // =====================================================================  THE IDEA TAB

    static final String IDEA = """
        <html><body style='font-family:sans-serif;font-size:13pt;color:#E4EBEA;margin:20px'>
        <h2>A cell that makes the membrane that makes the cell</h2>
        <p>In the early 1970s Humberto Maturana and Francisco Varela proposed that what sets a living thing apart is not
        what it is made of, nor that it reproduces, but how it is organised. It is a network of processes that keeps
        making the very parts that make up the network, and that holds itself together as a distinct thing in space.
        They called this <b>autopoiesis</b>, or self-making.</p>
        <p>In 1974, with Ricardo Uribe, they published a small computer model of the idea.</p>
        <h3 style='color:#F2B24C'>The chemistry</h3>
        <p><b>Making.</b> Beside the catalyst, two substrate particles become one link.<br>
        <b>Bonding.</b> Links join into chains. A chain that closes on itself is a membrane.<br>
        <b>Decay.</b> Every link, bonded or not, eventually falls apart into two substrate.<br>
        <b>Crossing.</b> Substrate can pass through the membrane. Links and the catalyst cannot.</p>
        <p>So the membrane keeps the links in, and the links repair the membrane. Take away either half and the other goes.</p>
        <h3 style='color:#F2B24C'>The missing rule</h3>
        <p>When Barry McMullin came to rebuild the model in the 1990s, the published rules turned out not to be enough. In the old
        FORTRAN source code he found a rule the paper had never mentioned: a free link next to a finished chain is not
        allowed to bond. Without it, they said, links made inside the cell stick to one another and none are left loose to
        mend a hole. McMullin and Varela reported this together in 1997.</p>
        <p>This lab lets you test it, and the answer is not quite the expected one. Take away the inhibition near chains
        and near the catalyst, and the spare links do vanish, just as they said. But the catalyst does not lose its wall.
        It ends up sealed inside a tight little shell with no room in it, and stays sealed <i>more</i> reliably than the
        roomy cell does. Here, at least, the missing rule is what gives the cell an inside, not what keeps it shut. That is a
        result about this version of the chemistry; the original may differ.</p>
        <h3 style='color:#F2B24C'>Reading the colours</h3>
        <p><b style='color:#F2B24C'>Amber</b> links belong to the first complete membrane.
        <b style='color:#4CC9B0'>Teal</b> links were made elsewhere or later. When the wall is all teal and still whole,
        the cell has outlived everything its membrane was made of.</p>
        <p>"Sealed" means watertight. Two chain ends that touch corner to corner count as closed even before they bond,
        because nothing in this world can squeeze between them.</p>
        <h3 style='color:#F2B24C'>Where this version departs from 1974</h3>
        <p>This is a reconstruction of the idea, not a port of the original code. The probabilities are not the 1974 ones; they were chosen by
        trial for cells that last. The catalyst stays put, which helps the cell. The optional flexible membrane is an addition
        that was not in the original.</p>
        <h3 style='color:#F2B24C'>What it does not do</h3>
        <p>It does not reproduce, it has no genome and it cannot evolve. The catalyst is a gift from the programmer: nothing
        in the dish makes one, and nothing wears it out. By Maturana and Varela's definition the cell is arguably alive
        all the same. By a definition based on evolution it plainly is not. That disagreement is the point of the lab.</p>
        </body></html>""";

    static JComponent ideaTab() {
        JEditorPane e = new JEditorPane("text/html", IDEA);
        e.setEditable(false); e.setBackground(BG); e.setCaretPosition(0);
        JPanel hold = new JPanel(new BorderLayout()) ; hold.setBackground(BG);
        e.setPreferredSize(new Dimension(760, 1150));
        hold.add(e, BorderLayout.WEST);
        JScrollPane s = new JScrollPane(hold); s.setBorder(null); s.getVerticalScrollBar().setUnitIncrement(16);
        return s;
    }

    static JPanel content() {
        JPanel root = new JPanel(new BorderLayout()); root.setBackground(BG);
        CardLayout cards = new CardLayout(); JPanel deck = new JPanel(cards); deck.setBackground(BG);
        deck.add(new Lab(), "0"); deck.add(new ExperimentPanel(), "1"); deck.add(ideaTab(), "2");
        String[] names = {"Dish", "Experiment", "The idea"}; Btn[] tabs = new Btn[3];
        JPanel bar = new JPanel(new FlowLayout(FlowLayout.LEFT, 6, 0)); bar.setBackground(BG); bar.setBorder(new EmptyBorder(12, 6, 0, 6));
        for (int i = 0; i < 3; i++) {
            int k = i;
            bar.add(tabs[i] = new Btn(names[i], () -> { cards.show(deck, "" + k); for (int j = 0; j < 3; j++) tabs[j].on(j == k); }));
        }
        tabs[0].on(true);
        root.add(bar, BorderLayout.NORTH); root.add(deck, BorderLayout.CENTER);
        return root;
    }

    // =====================================================================  CHECKS

    static void test() {
        boolean ok = true;
        for (Trial t : Trial.values())
            for (int seed = 1; seed <= 4; seed++) {
                Rules r = t.rules(); r.catalystSpeed = 0.05;
                Dish d = new Dish(30, 30, seed, r); d.plant(15, 15, true);
                int before = d.matter(); boolean sound = true, kept = true;
                for (int s = 0; s < 6000; s++) {
                    d.step();
                    if (s % 500 == 250) d.cut(d.rng.nextInt(d.n));
                    if (s % 10 == 0) { sound &= d.bondsSound(); kept &= d.matter() == before; }
                    kept &= d.type[d.cells.get(0).at] == Dish.CATALYST;
                }
                ok &= sound && kept;
                System.out.printf("%-20s seed %d  matter conserved: %-5s  bonds sound: %s%n", t.title, seed, kept, sound);
            }
        System.out.println(ok ? "All checks passed." : "SOMETHING IS WRONG.");
        if (!ok) System.exit(1);
    }

    public static void main(String[] args) {
        if (args.length > 0 && args[0].equals("--test")) { test(); return; }
        SwingUtilities.invokeLater(() -> {
            try { UIManager.setLookAndFeel(UIManager.getCrossPlatformLookAndFeelClassName()); } catch (Exception ignored) { }
            JFrame f = new JFrame("Autopoiesis Lab");
            f.setDefaultCloseOperation(JFrame.EXIT_ON_CLOSE);
            f.setContentPane(content());
            Rectangle s = GraphicsEnvironment.getLocalGraphicsEnvironment().getMaximumWindowBounds();
            f.setSize(Math.min(1080, s.width), Math.min(900, s.height));
            f.setLocationRelativeTo(null); f.setVisible(true);
        });
    }
}
