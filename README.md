# Autopoiesis Lab

**A cell that makes the membrane that makes the cell.**

![A cell gradually replacing its whole membrane, then healing a cut](images/autopoiesis.gif)

The bright star is a catalyst. The ring around it is a membrane. Amber links are the ones it started with; teal links are ones it made later. By the end of the clip every original link has gone, and the cell is still there. Then it gets cut open, and mends itself.

Autopoiesis Lab is a small desktop program about one of the most interesting answers ever given to the question "what is life?" You don't need to be a programmer to use it.

## The idea

In the early 1970s two Chilean biologists, Humberto Maturana and Francisco Varela, proposed that a living thing is best defined by how it is organised. It is a network of processes that keeps making the very parts the network is built from, and holds itself together as a distinct thing in space. They called this **autopoiesis**, meaning self-making.

In 1974, with Ricardo Uribe, they published a tiny computer model to show what they meant. This program is a reconstruction of it.

There are only four rules:

- **Making.** Beside the catalyst, two particles of substrate become one link.
- **Bonding.** Links join into chains. A chain that closes on itself is a membrane.
- **Decay.** Every link eventually falls apart into two particles of substrate again.
- **Crossing.** Substrate can pass through the membrane. Links and the catalyst cannot.

So the membrane keeps the links in, and the links repair the membrane. Each half exists because of the other.

![The same cell at the start, half way, and fully renewed](images/renewal.png)

## Running it

You need Java 17 or later. There is nothing to install or build.

```
java AutopoiesisLab.java
```

![The main window](images/dish.png)

## Things to try

1. **Watch the planted cell.** The amber line at the bottom shows how much of the first membrane is left. The seed it opens with, 31, was picked because it goes well: the whole membrane is replaced in about 13,000 steps. Press **Next seed** to meet some less fortunate cells.
2. **Cut it.** Drag the mouse across the membrane. In a test of 193 cells, 176 had closed the wound within 100 steps.
3. **Poison the catalyst.** No new links are made, and the next break is never repaired.
4. **Start from scratch.** One catalyst and no membrane. It may take a few hundred steps to enclose itself, or tens of thousands, or it may never manage it. In 24 test dishes, 20 closed within 40,000 steps.
5. **Switch off chain inhibition**, then **no bonding beside the catalyst**, and see what sort of cell you get. The next section explains why this matters.
6. **Draw it the 1974 way**, with circles, squares and an asterisk.

## The missing rule

When Barry McMullin set out to rebuild the 1974 model in the 1990s, he found that the published description was not complete. The original program contained another rule that the paper had not mentioned: a loose link lying next to a chain is not allowed to bond. He and Varela reported in 1997 that this rule was essential.

Here you can switch it off. The **Experiment** tab grows the same planted cell many times, with one thing changed in each row.

![Results of the experiment](images/experiment.png)

Two rows are there as warnings. The ring that never decays is sealed 100% of the time, but renews nothing: it is a fossil. The poisoned cell shows what happens to the wall when nobody is mending it.

The surprise is in the second and third rows. Without the inhibition rules the cell does **not** fall apart. It stays shut *more* reliably than the full version. But look at the room inside. With both rules off it drops from 19 spaces to about 1. The catalyst has walled itself into a tomb.

![A cell with an inside, and a catalyst in a tomb](images/cell-and-tomb.png)

In this version, then, the missing rule is not what keeps the cell shut. It is what gives the cell an inside.

## How far to trust this

- It reconstructs the idea. It is not a port of the 1974 program or of McMullin's, and its results do not refute theirs.
- The probabilities were chosen by trial, for cells that last. The catalyst is fixed in place, which helps the cell.
- When a link decays, the pieces go to the nearest empty space, even if that is a few squares away.
- "Sealed" means watertight. Two chain ends that touch corner to corner count as closed, even before they bond, because nothing in this world can squeeze between them.
- The flexible membrane is an addition that was not in the original.
- The cell is mortal. With everything switched on, it was sealed for 71% of the time on average, and for only 50% of the last quarter of each run.

To check that matter is conserved and every bond is sound:

```
java AutopoiesisLab.java --test
```

## Is it alive?

| | |
|---|---|
| Does it maintain itself? | Yes, for a while |
| Does it copy itself? | No |
| Does it vary? | No |
| Does it keep producing anything new? | No |
| What did the programmer put in by hand? | The catalyst, which nothing in the dish makes and nothing wears out, and in the planted start, the first membrane |

By Maturana and Varela's definition, arguably yes. By any definition that asks for evolution, no.

## Further reading

- F. Varela, H. Maturana and R. Uribe, "Autopoiesis: the organization of living systems, its characterization and a model", *BioSystems*, 1974.
- B. McMullin and F. Varela, "Rediscovering Computational Autopoiesis", Santa Fe Institute working paper 97-02-012, 1997.

By Mario Gianota, with Claude.
