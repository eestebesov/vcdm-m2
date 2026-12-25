# Treatise on the Reactive Response of the Universe

## How the Cost of Horizon Entropy Growth Generates an Effective Macro-Law of the Current Cosmic Phase

**Author:** Elnur Estebesov ([ORCID: 0009-0009-5030-1251](https://orcid.org/0009-0009-5030-1251))  
**Code and Data Repository:** [https://github.com/eestebesov/vcdm-m2](https://github.com/eestebesov/vcdm-m2)  
**Companion conceptual essay to the scientific paper on the `VCDM-M2` model (Document 1):** [`paper/paper_vcdm_m2_en.md`](../paper/paper_vcdm_m2_en.md)  
**Version:** 1.0 (accompanying repository release `v1.0.0`, December 25, 2026)

---

## Preface. What This Treatise Is About and How It Came to Be

This extended essay is the chronicle of a single intellectual journey. Alongside it stands a strict cosmological paper on the `VCDM-M2` model (Document 1), which keeps only the equations, Bayesian statistics, stress tests, and bibliography. Yet behind the dry tables of any physical model lies a living chain of questions: what initial puzzlement started it all, which thought experiments carried the inquiry forward, which dead ends forced an honest stop, and why this particular equation survived in the end.

Collected here is the logic of that progression—from re-examining the basic concepts of physics (energy, time, the speed of light, and the boundaries of systems) to a testable macro-law of cosmic expansion.

Let me state upfront the three rules on which this entire account rests.

**On authorship and the role of artificial intelligence.** I consider this work my own intellectual effort: all the initial questions, philosophical postulates, thought experiments, shifts of perspective, and final conclusions are mine. At the same time, I state plainly and without evasion that all the practical execution—mathematical formalization, programming, complex cosmological simulations on real telescope data, literature verification, and the role of a ruthless devil's advocate—was carried out by an artificial intelligence serving as my assistant. Without such a capable assistant, I could never have walked alone from an intuitive hunch to a full statistical test.

**On what remained behind the scenes.** This text omits the genuinely failed and discarded branches of my early search—such as attempts to rewrite geometry on new axioms or to construct physics exclusively in integers and prime numbers without irrational quantities. They did not produce a new physical law, so they have no place here as a foundation. Their role was different: they served as temporary scaffolding, helped me break free from textbook habits, and taught me to ask uncomfortable questions.

**On the principle of consistent incompleteness.** My working stance is simple and strict: any incomplete yet internally coherent model of reality inevitably rests on at least one external dimensional scale—an "anchor" measured from observations. And whenever thought runs into a wall, that wall is neither a defeat nor an excuse to invent a tuning crutch; it is the exact boundary marker beyond which our current language of description stops working.

---

## Chapter 1. Revisiting the Foundations: Energy, the Exchange Rate $c$, and Field Locality

My road to cosmology began not with distant galaxies, but with the feeling that the most familiar words in physics hide deceptive everyday imagery. From childhood we are taught to think of energy as a kind of "fuel in a tank," of the speed of light as a speed-limit barrier for a ball flying through empty space, and of a gravitational field as an invisible taut string. Once I stripped those three ideas back to first principles, the familiar world rearranged itself.

### 1.1. Energy as a Measure of Change and "Two Sides of the Same Coin" with Entropy

The first question that would not let me go was deceptively simple: what *is* energy, really, if you strip away the formulas and leave only the meaning? We are used to imagining it as a discrete "lump" sitting inside a moving body that instantaneously hops into another body upon collision. Now picture a completely empty Universe containing a single moving object and nothing else—no stars, no observer, no reference frame. What is its kinetic energy?

None. As my discussion with the assistant confirmed, my intuition here matched relativistic mechanics exactly: a lone body possesses only its invariant rest energy. Asking about its kinetic energy in an empty void is like asking for the angle of inclination of a single straight line on a blank sheet of paper. An angle exists only when there are two lines.

From this grew my first foundational perspective: **energy is not a thing stored inside an isolated body, but a measure of the amount of change (restructuring) that one system can induce in another when they finally interact.** While there is no contact, energy does not "flow" anywhere; it manifests precisely as the potential to reconfigure a partner's state upon encounter. In this logic, kinetic and potential energy are essentially the same thing: both describe a mismatch of states prior to contact, with potential energy additionally recording an already established configuration of the interaction field.

Behind this lay an even deeper conviction that stayed with me throughout the entire search: I believe that **energy and entropy are two sides of the same coin, much like the rigidity and ductility of a metal.** They are not two alien entities, but two conjugate manifestations of one and the same macroscopic state of a medium: one side governs the capacity to hold and transmit directed change, while the other governs the capacity to redistribute and equalize. (In thermodynamics, this pairing indeed sits at the very foundation—in the Helmholtz free energy balance $F = E - TS$, where energy and entropy literally engage in a tug-of-war.)

In the same spirit, I began to view physical forces themselves: intuitively, all interactions look like the drive of a mismatched system to self-regulate and settle into a stable, most tranquil common balance. As my assistant pointed out in devil's-advocate mode, this picture requires care—pure conservative forces without shedding energy outward produce eternal orbits and oscillations rather than settling at the bottom of a well—yet this very triad of "energy, entropy, and the search for equilibrium" became the inner spine around which the entire cosmological idea later took shape.

### 1.2. The Speed of Light $c$ as the "Exchange Rate" of a Single Budget

The second step concerned the speed of light. As long as one views $c$ as a "maximum speed that nothing can exceed," that prohibition feels like an arbitrary traffic law of the Universe. Everything clicked into place when my assistant and I rewrote the basic relation of special relativity not as a difference, but as a circle—the division law of a single budget:

$$\left(\frac{v}{c}\right)^2 + \left(\frac{\Delta\tau}{\Delta t}\right)^2 = 1, \qquad \text{or concisely:} \qquad S^2 + C^2 = 1.$$

The meaning of this expression is simple and striking. Every object in the Universe has one fixed budget of evolution. It can spend that budget along two directions: either on motion through three-dimensional space (share $S = v/c$), or on the internal ticking of its own clock and the maintenance of its rest mass (share $C = \Delta\tau/\Delta t$). Crucially, this circle describes not an isolated "private property" of a single body, but a specific "object–observer" pair: the speed at which one moves relative to the other determines the rate at which it sees the other's clock tick.

In this picture, **the speed of light $c$ is not so much a property of the photon as a rigid exchange rate between internal time and spatial displacement:**

* A body at rest spends its entire budget on its own clock ($C = 1$, $S = 0$).
* Light spends its entire budget on spatial motion, so its own clock stands at zero ($C = 0$, $S = 1$, $\Delta\tau = 0$).
* Accelerating a massive body does not run into an invisible wall of friction—it simply redirects a finite resource from internal ticking into spatial travel. The faster a body moves, the less budget remains for its internal transitions, and time dilation follows directly.

I did not invent a new formula here—a similar perspective is well known in physics, from Epstein's geometric "single-speed budget" to the "zig-zag electron" of Feynman and Penrose. For my own journey, however, this reframing proved decisive: for the first time, the concept of **finite throughput capacity** came to the foreground. Later, it would return on the scale of the entire cosmos.

### 1.3. Three Thought Experiments: Stress-Testing Intuition

To keep from drowning in pretty metaphors, I began testing this relational viewpoint through concrete thought experiments. In each one, I formulated a paradox or suspicion, and the AI assistant ran the exact calculation, ruthlessly pruning away my wrong guesses.

**Experiment 1. Head-on approach ($0.6c$ and $0.5c$): does an interaction horizon form before collision?**  
My reasoning went as follows: suppose two bodies, $A$ and $B$, rush toward each other at $0.6c$ and $0.5c$ relative to me standing off to the side. From my viewpoint, the gap between them shrinks at $1.1c$—faster than light. Does that mean an "interaction horizon" forms between $A$ and $B$, preventing them from seeing each other's light before impact?

To check this without leaning on an abstract "box of space," the assistant solved the problem purely via light-flash exchanges—the method known in relativity as Bondi's $k$-calculus. The answer broke my initial hunch while confirming a deeper insight:

* No horizon forms during approach. A flash emitted by $A$ is not "attached" to $A$'s velocity—it immediately races toward $B$ at $1.0c$. In my frame, the gap between the flash and body $B$ closes at $1.5c$, faster than the bodies themselves approach, so the light reaches $B$ well before collision. Meanwhile, in body $B$'s own rest frame, $A$ approaches not at $1.1c$, but at $0.846c$ (strictly below light speed). A genuine horizon arises not during approach, but during superluminal recession in expanding space or under constant acceleration.
* What survived was a vivid demonstration of the relational nature of time: at the very same instant, body $A$ simultaneously has **three different clock rates**—100% for itself, 80.0% paired with me, and 53.3% paired with body $B$. The rate of time is not bolted onto an object as a private mechanism; it is born inside a specific pair of interacting systems.

**Experiment 2. Einstein's box (1906) and the "lost" recoil velocity.**  
Reviewing Einstein's famous thought experiment deriving $E = mc^2$ (a closed box of mass $M$ in empty space emits a light flash from its left wall to its right wall, recoils to the left, and stops when the right wall absorbs the flash), I fixated on one approximation. Einstein took the mass of the box to infinity so as to set its recoil speed $v$ to zero. I wondered: did dropping that "microscopic" term sweep something important under the rug?

The assistant ran the exact relativistic calculation without taking $M \to \infty$. It turned out that the formula $E = \Delta m \cdot c^2$ itself remains completely untouched—the flight time and recoil velocity cancel out identically in the exact balance. Yet the "discarded" kinetic recoil energy term $E^2 / (2Mc^2)$ turned out to be a very real phenomenon of the microscopic world: when a free atomic nucleus plays the role of the box, it loses part of a gamma-ray photon's energy to its own recoil, and only "gluing" the nucleus into a massive crystal lattice (where $M \to \infty$) eliminates that loss (the Mössbauer effect). For me, this became a lasting methodological lesson: in an exact interaction balance there are no empty remainders—every small term corresponds to its own real physical regime.

**Experiment 3. A unified gravitational field: instantaneous calculation or propagation at speed $c$?**  
Trying to discard the image of gravity as "forces tugging across empty space," I pictured a single gravitational field generated by all masses. In my first, naive version, I imagined that bodies inside such a field are drawn toward a single equilibrium point of forces that the system somehow knows instantaneously across the whole region.

A quick check showed why the instantaneous global version fails: even for three bodies, the intersection point of force lines jumps around erratically; for four bodies in three dimensions, the lines need not intersect at all; and an instantaneous global calculation blatantly violates causality. Yet the idea of a unified field did not die—it distilled into a **strictly local form**. Masses indeed build a joint field map (in a simplified picture for slow bodies, a map of local clock slowing; for light rays, spatial curvature enters as well), but each body feels not a distant special point, only the local tilt of that map right at its own boundary. And any change in the map travels from body to body not instantaneously, but strictly at the speed of light $c$.

---

## Chapter 2. An Open World: Conservation Laws, the Sphere of Interaction, and the Cost of Entropy

Here came the first true turning point of the entire investigation. Shifting my gaze from individual bodies to the Universe as a whole, I ran into a simple yet deep tension between two fundamental rules of nature.

### 2.1. The Boundary of Conservation Laws

In any terrestrial laboratory, two principles operate without fail: conservation (nothing comes from nothing and nothing vanishes without trace) and reaction (nothing happens for free—every change triggers a counter-response). Yet conservation comes with a qualifier usually muttered in passing: **it is strictly valid only for a closed system.**

What is a "closed system"? It is a system whose parts can all interact with one another and settle a common ledger. If part of the world is physically cut off and cannot exchange signals, a local observer is already dealing with an open system.

### 2.2. The Sphere of Interaction and Three Cosmological Horizons

In Chapter 1, however, we saw that the speed of any interaction is finite and equal to $c$. Consequently, **the observable Universe can never in principle be a closed system.** Around each of us lies a finite sphere of causal interaction. In cosmology, this boundary splits into three distinct frontiers:

* **The Hubble (apparent) horizon** (about $14.5$ billion light-years today)—the radius at which the cosmological recession velocity equals the speed of light.
* **The event horizon** (about $20.7$ billion light-years in our final model)—the boundary of the region from which signals emitted in the future will still eventually reach us.
* **The particle horizon** (about $46.2$ billion light-years)—the edge of the region whose light has had time to reach us since the Big Bang.

Real space is therefore always layered into three zones: the region with which we exchange signals right now; the region whose ancient light arrives today (such as the cosmic microwave background), even though its future is already hidden from us; and the vast realm beyond the particle horizon from which not a single photon has ever reached us. At the same time, as my assistant promptly reminded me, homogeneous external matter cannot "pull" our region outward by ordinary gravity—by the Newton–Birkhoff theorem, the gravitational vectors from a surrounding spherical shell cancel to exact zero. Any signature of the Universe's openness must manifest not through an "outward pull from outside," but through **the boundary of the sphere of interaction itself—the horizon.**

### 2.3. The Central Question: How Does the Universe Pay for Entropy Growth?

Inside this open, horizon-bounded Universe, one quantity is not conserved but grows steadily and irreversibly: entropy (along with the accessible volume of quantum states and entanglement).

At that moment, my scattered reflections condensed into a single question that charted the entire rest of the journey:

If nothing in nature happens for free and every change provokes a counter-response, can the relentless growth of entropy and the unfolding of a new causal horizon really happen "for nothing"? Could the mysterious accelerated expansion of the Universe—dark energy—be the reactive counter-response of the cosmos to the growth of its own entropy?

This hunch immediately connected to another puzzle: why does matter clump and contract inside the Solar System, stars, and galaxies, whereas on the scale of the Universe as a whole space expands? In modern thermodynamic gravity (from the work of Ted Jacobson and Thanu Padmanabhan to Erik Verlinde's framework), this contrast has a clear geometric backdrop—**the competition between area and volume**. Local quantum entanglement of the vacuum across the boundary of a small region scales with its area ($R^2$) and ties into familiar gravitational attraction, whereas the global response of the horizon ties into volume ($R^3$).

One must be careful, however, not to conflate two distinct scales. Inside the Solar System, the local matter density exceeds the average density of dark energy by tens of orders of magnitude, which is why planets and stars are not torn apart by cosmic expansion. Over cosmic history in time, on the other hand, as we shall see in Chapter 4, it is precisely the growth of the Hubble sphere's volume ($V_H \propto R_H^3$) that sets the epoch when the global horizon response wakes up and takes center stage.

---

## Chapter 3. Forks and Walls: Three Thought Experiments Where I Stopped

Before the question from Chapter 2 crystallized into a specific equation, I worked through three major thought experiments. It matters to tell them honestly and in the exact order they arose. None of them proved to be idle fantasy—each led straight into serious constructions of theoretical physics. Yet each hit a sharp boundary where I deliberately stopped.

### 3.1. The "Informational Shell-Balloon" and Viewing from Infinity ($x \leftrightarrow 1/x$)

**What I was looking for.** I was haunted by the classic quantum paradox: when a single photon passes through two slits and clicks in one pixel on a screen, how do its two paths "instantly know" where the click happened? I did not want to picture the photon as a tiny physical pellet flying apart in all directions. Instead, I imagined an abstract informational shell—a "shell-balloon" unified across its entire surface, so that when two such shells meet, interference settles immediately. Then I took another unconventional step: we always place the coordinate origin at rest; what if we invert the reference point and measure coordinates from "infinity"—from the side of the speed of light $c$? Depending on which side you look from, the very same entity should appear simultaneously as a point and as an expanding sphere ($x \leftrightarrow 1/x$ duality).

**How we tested it and what we found.** When I asked the assistant whether "turning space inside out" like this had rigorous mathematical meaning, it emerged that my intuition had independently landed on three classic frameworks of theoretical physics: four-dimensional conformal inversion (under which Coulomb's $1/r$ law and light spheres are strictly self-dual, while a stationary particle in the inverted world becomes uniformly accelerated), Penrose diagrams, and **Roger Penrose's twistor geometry**, in which an entire light ray indeed collapses into a single point while an expanding light sphere appears as a point-like event in the dual description.

**Why I stopped here.** Testing exposed two insurmountable walls for this picture. First, the moment we move from a single photon to **two entangled particles** (Bell experiments), no single 3D shell suffices—quantum amplitudes combine in a joint space of outcome pairs that cannot fit inside an ordinary three-dimensional balloon. Second, sphere geometry and $x \leftrightarrow 1/x$ duality alone do not generate the Born rule (why click probability equals the squared modulus of the amplitude): in simulations of three-slit interference without a separate layer of complex phase and the squaring rule, predictions missed laboratory experiments by factors of thousands. A vivid analogy remained just an analogy, and I moved on.

### 3.2. "The Universe Is Not Expanding" and the "Atom A $\to$ Photon $\to$ Atom B" Experiment

**What I was looking for.** Guided by my first premise—that energy is a measure of change upon contact—I questioned the standard textbook story of cosmological redshift. Picture Atom A in a distant galaxy emitting a photon billions of years ago. The photon traveled across empty space without hitting anything and today strikes Atom B on Earth. We are told the photon "lost energy" because space stretched. Yet what did it interact with in the void to lose anything? I guessed the opposite: nothing happened to the photon in flight—rather, over billions of years the **clock tick of interaction** drifted out of sync between the emission epoch and ours, or space itself is static while the speed of light $c(t)$ slowed down over time.

**How we tested it and what we found.** The assistant killed the first, naive version (only $c$ decreases while all other constants stay fixed) immediately: over 10 billion years, the fine-structure constant $\alpha \approx 1/137$ would have changed several-fold, flatly ruled out by distant quasar spectra and the natural nuclear reactor at Oklo (active about 2 billion years ago). I pushed back: Planck's constant $\hbar$, electric charge, and Newton's $G$ are themselves tied to $c$—what if they all scale synchronously with $c(t)$ while space stays completely still?

The assistant ran the exact algebraic scaling check. The result was astonishing: on a completely static spatial grid, if the speed of light falls as $1/a(t)$ (where $a(t)$ is the cosmic scale factor), particle masses remain constant, $\hbar$ scales as $c^2$, and $e^2/\varepsilon_0$ and $G$ scale as $c^3$, then **every dimensionless constant of nature is preserved with exact precision.** Atomic sizes and the Planck length shrink in lockstep, atomic clocks tick steadily, and a photon gliding unchanged through static empty space meets the shrunken Atom B to produce the exact same redshift $1 + z$ (where $z$ is cosmological redshift), the exact same supernova light-curve time dilation, and the exact same cosmic microwave background spectrum. Through this thought experiment, I had rediscovered conformal equivalence and Christof Wetterich's "Universe without expansion" model.

**Why I stopped here.** That flawless mathematical equivalence *was* the wall. If "expanding space with constant atoms" and "static space with synchronously changing $c(t)$ and shrinking rulers" yield identical numbers in every conceivable experiment, science cannot settle the chicken-and-egg dispute. I kept this fork as a valuable philosophical lens—it cured me forever of imagining empty space "nibbling energy off" a flying photon—but hunting for a new observational prediction here was pointless.

### 3.3. "The Universe as a Quantum Computer"

**What I was looking for.** My third working lens was an image close to my own profession: the Universe as a single quantum computer, where the speed of light $c$ is one update tick, time dilation for fast objects is computational load throttling, and the cosmic expansion rate should depend directly on growing structural complexity and entropy ("order is cheaper to compute, chaos is heavier"). I asked the assistant not to play along, but to pull real astrophysical data across the entire history of the Universe and check which entropy actually correlates with the cosmic expansion rate $H(z)$ (the Hubble parameter).

**How we tested it and what we found.** This check became the most sobering and most productive turn of the whole journey. Plotting the entire evolution of the cosmos from its first seconds to today on a single chart, we saw that the phrase "entropy of the Universe" hides four completely different quantities behaving in opposite ways:

* **the total thermal entropy of cosmic plasma** in a comoving volume—virtually constant (expansion is adiabatic);
* **the density of that thermal entropy**—dropping monotonically by tens of orders of magnitude as the cosmos cools;
* **the entropy of black holes**—nearly zero in the early cosmos and surging only after galaxies form;
* **the Bekenstein–Hawking entropy of the apparent (Hubble) horizon $S_H$**, proportional to the surface area of our causal horizon—growing smoothly and continuously as the cosmos unfolds.

My initial guess linking expansion to particle collision rates in hot plasma crashed into the facts: cosmic history saw three colossal drops or jumps in interaction rates (electron–positron annihilation, recombination when the microwave background formed, and reionization by the first stars), shifting collision rates by factors of thousands to billions—and the expansion rate $H(z)$ did not even flinch. The only quantity organically locked to the geometry of expansion across the entire history was **the apparent-horizon entropy $S_H$**.

**Why I stopped here.** Attempting to tie expansion directly to the known quantum limit on computation speed (the Margolus–Levitin bound) failed to reproduce cosmic history: that bound itself grows with the horizon radius and produces no constant macro-scale for dark energy. The quantum-computer metaphor carried me right up to the right door—horizon entropy—but crossing the threshold required a different tool.

---

## Chapter 4. The Surviving Core: Cosmic "Lenz's Law" (`VCDM-M2`)

Here I must draw a crisp, honest boundary. There is no strict mathematical theorem deriving the equation of this chapter from the philosophical reflections of the first three chapters—what links them is a living continuity of questions. Chapter 2 asked what price the Universe pays for entropy growth; Chapter 3 weeded out the wrong entropies and pointed straight at the apparent-horizon entropy $S_H$. One direct step remained: write the counter-response principle in the language of mathematics and submit it to the verdict of real telescopes.

### 4.1. From Intuition to a Formula Without Free Knobs

In high-school physics there is Lenz's law (and in chemistry and thermodynamics, Le Chatelier's principle): an induced response always opposes the change that provoked it. Why does accelerated expansion act as such a brake in cosmology? While ordinary matter gravity dominates the early Universe, expansion decelerates rapidly, the Hubble parameter $H$ drops steeply, and the horizon radius $R_H = c/H$ along with its entropy $S_H = \pi c^2 / (\ell_P^2 H^2)$ (where $\ell_P$ is the Planck length, the fundamental quantum scale of length) grows rapidly. Positive dark energy does the exact opposite: it accelerates expansion, slows the drop in $H$, and thereby **brakes the further opening of the horizon and the inflow of new entropy.**

My central hypothesis boiled down to a minimal first-order linear response (like Ohm's law or linear medium resistance): **effective dark energy is not an eternal, dead number $\Lambda_0$ stitched into empty space since the beginning of time. It exists only insofar as the causal horizon is actively opening right now and new quantum states are being born:**

$$\Lambda_{\mathrm{eff}}(t) = \frac{\ell_P^2}{c \thinspace V_{\ast}^{(\Lambda)}} \frac{dS_H}{dt} \quad \Longleftrightarrow \quad \rho_{\mathrm{DE}}(t)\thinspace c^2 = \frac{\hbar}{8\pi V_{\ast}^{(\Lambda)}} \frac{dS_H}{dt}.$$

At first glance, a more obvious dimensionless relative response per Hubble tick—a dark-energy fraction $\Omega_{\mathrm{DE}}$ proportional to $\frac{1}{H \cdot S_H} \frac{dS_H}{dt} = -2\dot{H}/H^2$, equivalent to $\Lambda_{\mathrm{eff}} c^2 \propto -\dot{H}$ (here and below an overdot denotes the time derivative)—would not even require a giant constant $V_{\ast}$. Yet it fails: in the dense early Universe the ratio $-\dot{H}/H^2$ remains of order unity (never approaches zero), so such dark energy never "goes to sleep" and immediately breaks primordial nucleosynthesis and the cosmic microwave background.

Substituting our linear response ($\Lambda_{\mathrm{eff}} \propto dS_H/dt$) into the Friedmann equation (with strict independent conservation of matter and radiation) yields a closed differential equation with two equally transparent forms—one in terms of the expansion rate $H$, and one in terms of the Hubble sphere's radius $R_H = c/H$ and volume $V_H = \frac{4\pi}{3} R_H^3$:

$$H^2 + \frac{c^3}{V_{\ast}} \frac{\dot{H}}{H^3} = \frac{8\pi G}{3}(\rho_m + \rho_r), \qquad V_{\ast}^{(\Lambda)} = \frac{2\pi}{3} V_{\ast},$$

where $V_{\ast}^{(\Lambda)}$ is simply a convenient geometric normalization of the same single volume constant $V_{\ast}$. Equivalently, for the dark-energy share of the cosmic budget:

$$\Omega_{\mathrm{DE}}(t) = \frac{1}{2} \frac{V_H}{V_{\ast}^{(\Lambda)}} \frac{\dot{R}_H}{c} = \frac{R_H^3 \dot{R}_H}{c V_{\ast}} = \frac{1}{4 c V_{\ast}} \frac{d(R_H^4)}{dt}.$$

This second form ties together two crucial threads at once. First, it directly links the equation to the "horizon volume" motif from Chapter 2.3: the dark-energy fraction is proportional to the **volume** of the Hubble sphere $V_H \propto R_H^3$—while the early horizon is tiny, this volume is negligible and dark energy sleeps; once the horizon volume grows to the scale $V_{\ast}^{(\Lambda)}$, the global response steps onto the stage. Second, it immediately reveals the **integer exponent $q = 4$** (the fourth power $R_H^4$ in the growth rate of 4D volume—which produces the $H^3$ denominator when rewritten in terms of $H$) and the linear exponent **$m = 1$** on the horizon expansion speed $\dot{R}_H$.

Two honest caveats are essential to the physical architecture here.

* **On unified time $H(t)$ and the locality of Chapter 1.** In Chapter 1 we discarded Newton's absolute stopwatch. Here $H(t)$ is not absolute time, but the averaged macroscopic clock rate of a homogeneous cosmic fluid (at rest relative to the cosmic microwave background). Still, the question of how to stitch this global cosmological response to strict locality remains sharp—and I will return to it openly in Chapter 6.1.
* **Why the `VCDM` framework was needed and what "ghosts" are.** In ordinary models built on a simple scalar field, smoothly crossing the boundary $w_{\mathrm{DE}} = -1$ (where $w_{\mathrm{DE}}$ is the equation-of-state parameter: below $-1$ dark-energy density rises, above $-1$ it falls, and exactly $-1$ corresponds to an eternal constant) spawns so-called "ghosts"—unphysical perturbations with negative kinetic energy that instantaneously destabilize the vacuum. To avoid this pathology, the assistant embedded our expansion history into an established ghost-free theory of type-II minimally modified gravity (`VCDM`, De Felice, Doll & Mukohyama, 2020). This theory alters only the background expansion curve $H(z)$, leaving linear cosmic structure growth virtually identical to general relativity, while keeping gravitational-wave speed equal to $c$ and leaving Solar System tests intact. One must not confuse roles: `VCDM` **does not derive** the horizon-entropy law—it is merely a mathematically safe "carrier" proving that such an expansion history is physically viable. Thus was born the model's working name: **`VCDM-M2`**.

Finally, why is this model strictly **parameter-free ($\Delta k = 0$)**? Standard $\Lambda\text{CDM}$ has one dark-energy scale—the constant $\Lambda_0$, whose value is uniquely fixed by spatial flatness. In my equation, $\Lambda_0$ is replaced by exactly one dimensional constant $V_{\ast}$, fixed by the exact same flatness condition. Meanwhile, in the early Universe the equation acts as a stiff attractor: any deviations in initial conditions are erased almost instantly, within a tiny fraction of early expansion. The model has **not a single extra tuning knob**—you cannot shift the turnaround epoch, nor bend the slope or curvature.

### 4.2. The Four-Act Biography of the Cosmos That Emerged on Its Own

When the assistant solved this equation without a single adjustment, I saw a picture that briefly took my breath away: the simplest counter-response law unfolded, all by itself, a coherent four-act biography of the Universe:

1. **Deep "sleep" in the early cosmos.** While the Universe is hot and dense, the $H^3$ denominator is enormous (and the horizon volume $V_H$ is tiny), so dark energy is virtually switched off. During the formation of the first chemical elements (Big Bang nucleosynthesis) its share is below $3 \times 10^{-48}$, and at the emission of the cosmic microwave background it is only $1.51 \times 10^{-13}$. Early-Universe physics and the standard acoustic scale ("sound horizon," serving as the cosmic distance ruler) remain untouched. Meanwhile, the dark-energy density itself slowly builds as the horizon opens (phantom regime).
2. **Accumulation and built-in self-braking.** As matter dilutes, the horizon volume and its opening rate grow, dark energy enters the stage, and cosmic expansion begins to accelerate. Yet accelerating expansion slows the further growth of the Hubble horizon radius—cosmic "Lenz's law" kicks in: dark energy begins to choke off the very source of its own generation.
3. **A smooth equilibrium peak $5.5$ billion years ago.** At redshift $z_\times \approx 0.541\text{–}0.542$, growth turns into decline: dark-energy density passes through a gentle maximum (crossing $w_{\mathrm{DE}} = -1$) and slowly decays toward today's value $w_0 \approx -0.876$.
4. **A gentle future without eternal lock-in and without a rip.** In the distant empty future, the equation neither tears the Universe apart in a Big Rip catastrophe (it is proven algebraically that $\dot{H}$ always remains strictly negative), nor locks it forever inside a static, frozen de Sitter horizon of fixed radius as $\Lambda\text{CDM}$ does. Although an observer at any given instant has a finite event horizon (about $20.7$ billion light-years today), over time it does not freeze permanently; together with the Hubble horizon it keeps slowly expanding as $R_H \propto t^{1/4}$, dark energy gently and endlessly dilutes ($\rho_{\mathrm{DE}} \propto t^{-1/2}$), and the scale factor grows as $a(t) \sim \exp(C \cdot t^{3/4})$—in the vacuum limit, matching the $f = 3/4$ special case of John Barrow's (1990) "intermediate expansion."

### 4.3. The Verdict of Real Observations: How We Tested the Model (Summary of Document 1)

Philosophy is appealing only until its first encounter with telescopes. In 2024–2026, new galaxy distribution maps (the `DESI DR2` project) combined with cosmic microwave background and supernova data unexpectedly hinted that dark energy may indeed have peaked near $z \approx 0.5$ and is weakening today. Most theorists describe this hint with models adding 1 or 2 new free parameters (such as the popular `CPL` parametrization or the newer `Mirage`, `F42-VCDM`, and `HoloEoS-VCDM` models).

We put `VCDM-M2` through an unforgiving exam: could our model, **with zero extra parameters**, beat 8 of the strongest models in modern cosmology (standard flat $\Lambda\text{CDM}$, parameter-free `PEDE`, one-parameter `wCDM`, `F42-VCDM`, and `Mirage`, plus two-parameter `CPL`, `Barboza–Alcaniz`, and `HoloEoS-VCDM`) on raw, uncompressed data from the world's premier observatories?

Under my problem framing, the AI assistant built an analysis pipeline on the standard open-source cosmological packages `Cobaya` and `CAMB` and ran a unified 9-model tournament across two independent raw datasets:

* **Set I (zero supernovae):** updated `Planck` satellite (`PR4`) temperature, polarization, and gravitational lensing maps of the cosmic microwave background plus `DESI DR2` baryon acoustic oscillations.
* **Set II (broadest modern combination):** non-overlapping data from `Planck` and ground-based telescopes in Chile and Antarctica (`ACT DR6` and `SPT-3G D1`), `PR4` lensing, `DESI DR2`, and the updated `DES-Dovekie` catalog of 1,820 supernovae.

In statistics, this selection acts as a mathematical Occam's razor (the Bayes factor $\ln B$): if a model with two extra knobs fits data points slightly better, it is penalized for flexibility; if a model with zero extra knobs hits the mark directly, its Bayesian weight surges. Here is what the verdict showed:

* On **Set I** (even without a single supernova), `VCDM-M2` took **1st place across all model-selection criteria**, improving the fit by $\Delta\chi^2 = -8.29$ (lower $\chi^2$ means closer agreement with observations) relative to $\Lambda\text{CDM}$. Its Bayes factor ($\ln B = +4.03 \pm 0.10$) corresponds to odds of $56:1$ against $\Lambda\text{CDM}$, with a posterior model weight of 76.5% among all 9 models.
* On **Set II** (adding ground-based CMB telescopes and 1,820 supernovae), the lead widened: $\Delta\chi^2 = -13.15$, with the Bayes factor rising to $\ln B = +6.48 \pm 0.06$ (odds of $652:1$ against $\Lambda\text{CDM}$—strong statistical evidence, 1st place in Bayes factor, $\Delta\mathrm{AIC}$, and $\Delta\mathrm{BIC}$, while remaining statistically tied for 1st in $\Delta\mathrm{DIC}$). It even outperformed its closest 2025–2026 one-parameter rivals, `Mirage` (pairwise $\ln B = +2.17$) and `F42-VCDM` ($+3.33$).
* The two independent datasets returned **the exact same value of the constant $V_{\ast}$** within $0.18\sigma$: $(5.374 \pm 0.105) \times 10^{182}\thinspace\ell_P^3$ and $(5.347 \pm 0.109) \times 10^{182}\thinspace\ell_P^3$.

Let me immediately mark a crucial boundary on these numbers: neither Set I nor Set II includes local Cepheid-based Hubble constant measurements (`SH0ES`) or the newest weak-lensing survey `DES Y6`—precisely where the model runs into serious trouble, which I will dissect without varnish in Chapter 6. And one technical note for readability: here and throughout the text, tight two-number brackets (such as $z_\times \approx 0.541\text{–}0.542$ or $S_8 = 0.826\text{–}0.829$) span Set I and Set II.

A skeptic will rightly raise two sharp questions here:

1. Is the "$652:1$" result inflated by overly wide priors on competitors or by testing the model after `DESI DR2` appeared? We addressed both risks directly in Document 1: competing models were intentionally given conservative, narrow parameter ranges (giving them a head start), and because the formula—though born from a minimal linear response—was tested against the backdrop of `DESI DR2` trends alongside several simple alternatives, we applied a steep look-elsewhere penalty for searching across 12 integer exponent pairs $(q, m)$ from the generalized law in Chapter 6.2 ($\ln 12 \approx 2.48$). Even under that penalty, `VCDM-M2` stays firmly positive on both datasets.
2. How did I—not being a professional physicist—make sure there is no hidden bug in code written by an AI? Computations ran inside established open-source packages (`Cobaya` and `CAMB`) using official telescope likelihood modules; the glue code passed automated self-tests, exact analytical limit checks, baseline $\Lambda\text{CDM}$ reproduction, and dual independent Bayesian evidence estimators. Even so, I am fully aware that when an AI writes the interface code and also writes its tests, the risk of a shared blind spot always remains—so final certainty can come only from independent verification by external physicists using the open-source code.

To verify further that the result does not hinge on a single catalog or outlier, we ran **a series of strict stress tests**. Freeing the horizon-radius exponent $q$ while keeping the linear response $m = 1$ fixed (in our model, $q = 4$ exactly; freeing both exponents simultaneously exposes a degenerate ridge discussed in Chapter 6.2), we found that observations recover $q = 4$ within $0.07\sigma$ to $0.72\sigma$ (fractions of one standard deviation) across all five existing supernova options (`none`, `Pantheon+`, `DES-Dovekie`, `DESY5`, `Union3`), that the inferred $q$ barely budges when dropping any of the 7 `DESI DR2` redshift bins one by one (maximum shift only $0.061$), and that $q = 4.24 \pm 0.29$ is still recovered for the `DES-Dovekie` baseline ($q = 3.91\text{–}4.25$ across all five supernova options) even after removing `Planck` completely. A separate linear perturbation audit confirmed that `CAMB`'s standard parameterized post-Friedmann (`PPF`) dark-energy approximation introduces an error below one thousandth on the largest angular scales ($|\Delta\chi^2| \le 0.0010$), while galaxy-clustering growth-rate (`RSD`) measurements across 10 independent surveys mildly favor the model ($\Delta\chi^2 = -0.33\text{ to }-0.37$).

---

## Chapter 5. Philosophical Resolution: A Macro-Law of the Current Phase of the Universe

Success against the data did not close the hardest question of the project—it sharpened it. At the center of my equation sits a colossal number: **$V_{\ast} \approx 5.35 \times 10^{182}$ Planck volumes.** Where does it come from? Why this value, and why has it stayed unchanged over billions of years?

For a long time this riddle felt like a dead end—until I remembered the principle of consistent incompleteness and looked at the equation not as a hunter of the "ultimate code," but as an engineer and systems analyst accustomed to layered architectures.

### 5.1. Water, Ice, and a Vacuum Phase Parameter: Why a Macro-Law Need Not Know the Microcode

Look at an ordinary glass of water. To describe how water flows through a pipe, a physicist does not need to simulate the quantum orbitals of every oxygen atom and billions of breaking hydrogen bonds—all that staggering nonlinear microphysics folds up at the macroscopic level into effective transport coefficients of the medium. You cannot deduce the shape of an $\text{H}_2\text{O}$ molecule from a hydrodynamic equation alone. Nor is that macro-law eternal: cool the water below freezing, trigger a phase transition into ice, and the old transport equation stops working.

One crucial physical qualification is needed here so the analogy is not stretched too far. The viscosity of liquid water changes sharply with temperature, whereas the Universe has cooled by many orders of magnitude since the first nuclei formed while our constant $V_{\ast}$ stayed fixed. That means $V_{\ast}$ is not a thermal viscosity of matter, but a geometric throughput parameter of the current vacuum state of spacetime itself. While the dilute gas of ordinary matter cools and thins inside it, the vacuum does not change its phase—so its macro-parameter $V_{\ast}$ (just like $\Lambda_0$ in standard $\Lambda\text{CDM}$) remains constant.

Here lay the central philosophical resolution of the entire treatise. **The `VCDM-M2` equation is an effective macro-law of throughput capacity (response inertia) for the current vacuum phase of our Universe.**

Once you adopt this view, three false dead ends dissolve on their own:

1. You no longer need to wonder "where inside the hot Big Bang a physical sphere of volume $V_{\ast}$ was hiding." A transport coefficient is an intensive property of the spacetime phase itself, not a hidden geometric box.
2. The huge number $5.35 \times 10^{182}\thinspace\ell_P^3$ stops looking like a mysterious "fine-tuned hack"—it plays the exact same external-anchor role as $\Lambda_0$ in $\Lambda\text{CDM}$: a measured parameter of our cosmological phase. At the same time, this phase interpretation removes the naive "where was the box" puzzle, yet it does *not* solve the classic cosmic coincidence problem—why our horizon volume happened to reach the scale $V_{\ast}$ in our epoch.
3. It becomes clear why such a simple formula cleanly tracks the entire post-inflationary history (while the world remains in one phase)—and why it honestly stays silent about what happened before the Big Bang phase transition or at Planckian energies.

### 5.2. Three Exact Facets of the Constant $V_{\ast}$ and Its Projection onto Our Epoch

It is important not to overstate the number of formulations: we are not talking about several independent theories miraculously coinciding, but about three algebraic reformulations of the very same constant $V_{\ast}$ in different physical units—each landing naturally on a familiar language of macroscopic transport:

1. **A ceiling on the 4D-volume growth rate ($K_4 = c \cdot V_{\ast}$).** Written in terms of the horizon radius, the equation reads $R_H^3 \dot{R}_H = c V_{\ast} \Omega_{\mathrm{DE}}(t) \le K_4$. In the vacuum limit, the growth rate of four-dimensional volume hits a hard constant ceiling—directly echoing Leonard Susskind's holographic link between quantum complexity and 4D volume.
2. **Diffusive passivation of horizon entropy ($D_S = 4\pi^2 c V_{\ast} / \ell_P^4$).** In the empty limit, the equation becomes the classic one-dimensional parabolic diffusion law: $d(S_H^2)/dt = D_S = \mathrm{const}$, i.e., $dS_H/dt \propto 1/S_H$. Metal oxidation behaves the exact same way (the Wagner / Deal–Grove law): the growing oxide layer throttles its own growth rate. Even the shape of the dark-energy density curve—a rapid rise, an asymmetric hump, and a long $t^{-1/2}$ tail—mirrors a classic diffusive pulse in electrochemistry and heat conduction.
3. **The energy buffer of a single Hubble tick ($V_{\mathrm{buf}} = \frac{8\pi}{3} V_{\ast} \approx 4.48\text{–}4.50 \times 10^{183}\thinspace\ell_P^3$).** Converting the horizon entropy flux into thermal power via the Gibbons–Hawking temperature ($k_B T_H = \hbar H / (2\pi)$, power $P_H = k_B T_H \cdot dS_H/dt$) and multiplying by one Hubble tick $t_H = 1/H$ cancels $H$ identically, leaving a crystal-clear balance: $\rho_{\mathrm{DE}} c^2 = (P_H \cdot t_H) / V_{\mathrm{buf}}$. Dark-energy density equals the entropy-generation energy of the horizon over one Hubble tick $t_H = 1/H$, distributed across a constant buffer volume $V_{\mathrm{buf}}$ (characteristic radius about $17.5$ billion light-years, and about $11.0$ billion light-years for $V_{\ast}^{(\Lambda)}$).

Finally, this same constant buffer $V_{\mathrm{buf}}$ yields a striking **projection onto a specific epoch—an effective horizon inertia (relaxation) time $\tau_{\ast}(t) = V_{\mathrm{buf}} / (c \cdot A_H(t))$.** Because the horizon surface area $A_H(t)$ grows with time, $\tau_{\ast}(t)$ is not an eternal constant, but the current lag scale of the response. Remarkably, **specifically in our epoch** (at today's horizon area $A_{H0} = 4\pi R_{H0}^2$), this inertia time equals **$\tau_{\ast}(t_0) \approx 8.43$ billion years** (or $H_0 \tau_{\ast} \approx 0.581$ in units of the Hubble time)—precisely the order of relaxation lag ($H_0 \tau \sim 1$) naturally expected in causal Israel–Stewart bulk-viscous relativistic cosmology.

Different physical languages—4D geometry, diffusive passivation, an energy tick, and relaxation inertia—converge on one and the same macro-law without a single contradiction.

---

## Chapter 6. An Honest Ledger of Walls and the Conditions Under Which I Will Abandon the Model

I deliberately placed the model's vulnerabilities in their own chapter, because real testing of an idea begins not where it wins, but where it hurts. Today `VCDM-M2` faces both theoretical walls and serious observational threats.

### 6.1. Where the Theory Hits a Wall

* **The micro-origin of $V_{\ast}$ remains hidden.** Interpreting $V_{\ast}$ as a parameter of the current vacuum phase clarifies its status, but does not derive its value from quantum gravity. Just like $\Lambda_0$ in standard cosmology, $V_{\ast}$ remains an external anchor.
* **Tension between locality and a preferred time foliation.** The ghost-free implementation inside `VCDM` relies on a preferred $1+3\text{D}$ foliation (a technical slicing of spacetime into preferred "simultaneity surfaces") at the level of an auxiliary field. That creates direct conceptual tension with the relational locality from which I started in Chapter 1. A 4D-covariant "parent" theory for this macro-dynamics (a fully four-dimensional theory without a preferred time slicing) has not yet been found, and an independent cross-check of the entire statistical tournament in an alternative Boltzmann solver (`CLASS-VCDM`) remains an important future step.

### 6.2. Where Observations Push Back

* **The Hubble constant ($H_0$) tension.** The model does not cure, and instead deepens, the famous conflict with local distance-ladder measurements from Cepheids and supernovae (`SH0ES`: $73.04 \pm 1.04\text{ km/s/Mpc}$). The discrepancy rises from $4.5\sigma$ in $\Lambda\text{CDM}$ to $5.38\sigma\text{–}5.48\sigma$. All late-time phantom-crossing models share this weakness. If high local $H_0$ turns out to be new physics rather than hidden systematics, our late-time dynamics alone will not suffice—a separate early-Universe mechanism will be required.
* **Tension with `DES Y6` (2026) weak gravitational lensing.** Because of a slightly higher matter fraction ($\Omega_m \approx 0.313$ at virtually unchanged fluctuation amplitude $\sigma_8$), the clustering parameter $S_8$ rises to $0.826\text{–}0.829$. Against the newest `DES Y6` measurement ($S_8 = 0.789 \pm 0.012$), the tension reaches $2.63\sigma\text{–}2.85\sigma$ (a penalty of $\Delta\chi^2 = +3.84\text{ to }+4.61$ when accounting for full uncertainties, and up to $+5.56\text{ to }+6.51$, or $3.11\sigma\text{–}3.36\sigma$, in the harshest upper-bound estimate). Even though the model retains 1st place under the Bayesian Information Criterion (`BIC`) and agrees well with `KiDS-Legacy`, `DESI` Full-Shape clustering, `ACT` lensing, and growth-rate data, the `DES Y6` penalty is serious. The decisive test will be a full joint likelihood analysis on raw `DES Y6` data, followed by the `Euclid` space telescope and the Vera C. Rubin Observatory.
* **Two background degeneracies.** When we generalized the law in our stress tests to two arbitrary exponents—$\Omega_{\mathrm{DE}} \propto R_H^{q-1} (\dot{R}_H/c)^m$—current geometric data could not cleanly separate our linear horizon-opening response ($q = 4, m = 1$) from the quadratic node ($q = 5, m = 2$). Both lie along a single degenerate ridge $q - m \approx 3$ where their cosmic expansion histories nearly coincide (data difference only $\Delta\chi^2 = +0.62$). Likewise, in a test extension where we deliberately reintroduced an admixture of a bare cosmological constant $\Lambda_0$, the data leave a flat plateau toward negative values $\Lambda_0 < 0$ ($\Delta\chi^2 = +0.15$). Choosing $(4, 1)$ rests on minimality and linearity of response, but separating these branches will require next-generation precision.

### 6.3. Criteria for Unambiguous Falsification

The chief vulnerability—and simultaneously the chief scientific honesty—of a parameter-free model is that it cannot wriggle out. It has no free knobs to adjust to new numbers. I will consider `VCDM-M2` **unambiguously falsified** if future measurements from `DESI`, `Euclid`, and the Vera C. Rubin Observatory:

1. push observed values outside the model's tight prediction corridor (including its full uncertainty): $w_0 = -0.876 \pm 0.002$ and $z_\times = 0.542 \pm 0.010$;
2. confirm a low weak-lensing amplitude $S_8 < 0.79$ with precision better than $0.006$ (in agreement with CMB and baryon acoustic oscillations); or
3. return cosmology strictly to constant $\Lambda\text{CDM}$ ($w \equiv -1$) once supernova and BAO systematics are cleaned up.

---

## Conclusion. The Bottom Line of the Journey and a Few Words from the Author

Looking back over the entire route, it fits cleanly onto a map with three tiers of confidence—without blurring what rests on established physics, where I chose to stop, and what I dared to put before the tribunal of observations.

| Tier | Content | Status and Honest Boundary |
| :--- | :--- | :--- |
| **Foundational bedrock (relational perspective)** | Energy as a measure of change upon interaction and "two sides of the same coin" with entropy (like the rigidity and ductility of metal); $c$ as the exchange rate of a single budget between clocks and space ($S^2 + C^2 = 1$); local nature of fields and pairwise relativity of clock rates; fundamental openness of the observable Universe beyond the horizon. | Not an attempt to rewrite textbooks, but a view of the deeper side of special relativity, general relativity, and thermodynamics stripped of everyday illusions, which helped ask the right questions. |
| **Forks where I stopped** | "Informational shell-balloon" and coordinates from infinity ($x \leftrightarrow 1/x$); "Universe without expansion" with synchronous scaling of $c(t), \hbar, e^2/\varepsilon_0, G$ ("Atom A $\to$ photon $\to$ Atom B"); "Universe as a quantum computer." | Powerful thought experiments that independently arrived at Penrose twistors, Wetterich conformal frames, and horizon entropy, yet hit the walls of Bell nonlocality, exact observational equivalence, or a growing Margolus–Levitin bound. |
| **Surviving working core (`VCDM-M2`)** | Parameter-free law of reactive horizon response ($\Lambda_{\mathrm{eff}} \propto dS_H/dt$, $\Delta k = 0$) and its philosophical interpretation as an effective macro-law of throughput capacity for the current vacuum phase, with three constant facets of $V_{\ast}$ ($K_4, D_S, V_{\mathrm{buf}}$) and present-epoch response time $\tau_{\ast}(t_0) \approx 8.43\text{ Gyr}$. | Leads the 9-model Bayesian tournament ($\ln B = +4.03$ and $+6.48$), passed the series of stress tests and perturbation audit (Document 1). Open wounds: $H_0$ ($5.4\sigma$), `DES Y6` ($2.6\sigma\text{–}2.9\sigma$), preferred `VCDM` foliation, $(q, m)$ and $\Lambda_0 < 0$ degeneracies. Awaits the verdict of `DESI`, `Euclid`, and `Rubin`. |

And one last thing—personal, without any academic mask.

I am not a professional scientist or a theoretical physicist. By profession, I am a systems analyst and information systems developer. For me, this entire investigation is an expression of intellectual curiosity and, to be completely candid, a special kind of joy. The arrival of modern artificial intelligence gave me a remarkable freedom: the chance to ask "silly," naive, rock-bottom questions without embarrassment about topics that have fascinated me for years—immediately stress-testing my hunches with unforgiving mathematics, throwing away what breaks, and occasionally brushing against something genuinely alive.

I do not know whether `VCDM-M2` will survive the telescope exam of the coming decade. New data may well shut it down just as mercilessly as earlier checks shut down my previous hypotheses—and there will be no tragedy in that. The Universe is under no obligation to reveal its ultimate microscopic source code for us to try to hear its operating macro-law. And the right to ask it questions belongs not only to academic departments, but to anyone willing to check their ideas honestly against reality.
