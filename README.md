# YAEMS: Yet Another Electromagnetic Simulator
> [!WARNING]
> This work was made, in large part, by large language models. Standard disclaimers about garbage in = garbage out apply, but with the additional consideration of encountering sensible in = garbage out. I speak more on this in the section "Trusting YAEMS". This work is in beta, and is certain to have bugs. You can help make YAEMS better by reporting the bugs.

YAEMS is an agent-first 2.5D method of moments (MoM) RF solver and a 2D finite element method (FEM) DC solver. It is designed to accelerate agentic PCB design by giving a common set of tools for RF and DC simulation over MCP. YAEMS is small, very fast, and cross-platform. In benchmarking against [openEMS](https://www.openems.de/), it was found to receive similar answers typically around 90 times faster. In agentic tasks with both Sonnet and Opus 5.6,  having access to YAEMS decreased the average time-on-task by 80% for Sonnet and 58% for Opus, decreasing token costs by 59% and 57% respectively.

![Ten example components designed by agents with YAEMS](docs/img/boards.svg)

## Using YAEMS

First, install it:

`claude mcp add --scope user yaems -- npx -y @remdemango/yaems mcp`

Then, design as normal. When needed, your agent can call for YAEMS, which usually results in a design loop that looks something like this:

![A diagram of the YAEMS design loop](docs/img/design-loop.svg)

The agent will make an initial guess as to the geometry, then use YAEMS' built-in pass/fail functionality to screen against the figures of merit it was given or decided upon. It can do so in one of three different fidelity modes: `sketch`, `design`, and `signoff` in increasing order of fidelity. Ordinarily in the early phases it will use `sketch` to see if it is even close. If it isn't sure after that, it will often use `design`.

After determining it's in the ballpark, it will usually invoke the optimizer to explore the parameter space until it meets the set criteria. There is a fork in the road here, where either the agent will decide that the current overall design is insufficient and start over, or will prod further on what it thinks may be a final design with more detailed simulations and the `vary_fab` mode of the simulation, which varies manufacturing parameters to see if the design is stable to chosen manufacturing tolerances. This can either lead to a return to the drawing board, or a run at `signoff` to confirm the results.

> [!IMPORTANT]
> A common footgun is the agent dreaming up nonsensical figures of merit and tolerances, which can lead to weird geometries, slow/hung simulations, nonfunctional systems, and generally really unpleasant things.

![A 4x4 Butler Matrix designed using YAEMS](docs/img/butler-currents.png)

## Why use YAEMS?

Time and tokens. It is not that current frontier models cannot design RF components or tricky DC components, but that it takes them far longer to do so correctly than it would otherwise with YAEMS. In benchmarking, I found that, if permitted to, agents will often write their own simulators, which is time and token intensive. Agents also did not always have the wisdom to optimize programmatically, especially when the component was part of an overall task. The availability of YAEMS both eliminated the need to write their own simulator and acted as a thought primer in many cases to take good design habits, such as designing for manufacturing and checking for fit to figures of merit.

![Time per board for agents with and without YAEMS](docs/img/time-per-board.svg)

## Trusting YAEMS
Electromagnetics simulators once were considered some of the most difficult simulators to write, if not some of the most difficult engineering software in general -- about as difficult as writing a new CAD kernel. The incumbents in the field, such as Sonnet (disambiguation), Ansys, and Keysight had enormous moats not just in the level of skill required to write a performant and accurate solver, but years of momentum and trust. Every design in every device around you was almost certainly tested at least once, if not designed using optimization, in one of these suites. Hulking and expensive, they were pieces of software that are better described as being grown in an agricultural manner than anything intentionally engineered to be used. Immense in power, sure, but I have suffered at the hands of all the major suites just as anyone else who has worked on serious RF design work.

Before agents could write code like they can now, I recall a conversation with a colleague. He gasped when I said I was working on a MoM solver. It was too hard, he said. It took _teams_ years of work. He suggested I write an FDTD solver instead. FDTD is a simple algorithm for solving hyperbolic PDEs, but suffers from intense speed constraints relating to the domain restrictions. openEMS is a FDTD solver, for instance, as is the specialized suite Ansys Lumerical and its open source counterpart MEEP. Sonnet EM is a MoM solver, which gives it the curious 2.5D nature that YAEMS inherits. It lies at an intersection of tradeoffs, but as a meshed method still faces many of the same constraints as FEM solvers. But, I kept on, and it worked alright, if a little slow and janky.

The thing is that the math is out there. It had been out there the whole time, but in late 2026, it became apparent to me that the quality of language models for coding quickly approached the [superhuman level](https://geohot.github.io/blog/jekyll/update/2026/11/30/ai-is-smarter-than-me.html) required to competently implement it. How far could I push it, I wondered? This is how YAEMS was born. It quickly became apparent that it could meet the level of at least the 2D operating modes of open source solvers. The trouble with the proprietary solvers is that in many cases, the math is _not_ out there. It is tricky, even in this age, to ask the right questions to find this math for myself. The other thing it fell short on is trust. People trust HFSS and Sonnet EM -- _I_ trust them. But under years of cross-comparison with the open source solvers like openEMS, they too began to gain limited amounts of trust.

There is only one physical world. There is a region of correct answers in the parameter space of all answers. What about when that region is really small? Usually, to answer questions of that sort, it required a combination of divine inspiration/careful thought and a deep level of understanding and trust within your tools. Watching all the agentic PCB design going on, I pondered what this would look like in the new age. The inspiration was almost certainly supplied by a language model that made an ansatz and prayed, but what does it mean for an agent to trust and understand a tool? For one, it should be wrong in the same directions as its predecessors. Every token an agent outputs is informed by every scrapable thing that _has_ happened, so it will invariably make assumptions on how to use simulators that follow what _was_ true, regardless of what may be true now. This is why it is so pressing that YAEMS agree closely, as it does, to openEMS. Not just for the agent, but for the human behind it. We gain trust in drops, and any effort I can make to benefit from the trust we already have for the open source solvers is useful to not making this a huge waste of tokens. 

So take this to mean that I cannot tell you that YAEMS will answer you correctly, but that I made every effort possible to make it wrong in ways that we, and thus an agent, know to look for. Given that the two have different algorithms, the two will never be wrong in exactly the same way, but we can try to make them wrong in the same directions, often through modalities related by physics. Compared to openEMS, I find them within 1% in frequency of each other in most cases. In terms of measured boards from literature, I found YAEMS to mostly be within 2% in frequency, with the worst rates in antenna bandwidth of up to 40%. 


I have not fabricated any boards designed with YAEMS (yet! I'm working on it.), but the fact that it matches published results is reassuring, and the fact that it matches openEMS helps a lot to put my mind at ease, and hopefully yours too.

## The scope of YAEMS
YAEMS is not:
- A 3D solver
- A tool for humans (I mean, I guess you could? But there will be no GUI unless you prompt one into existence, and I won't merge it.)
- A CAD / generative design tool
- A signal integrity tool (not that this tool _shouldn't_ exist!)
- An analog design tool (^)
- ECAD specific (with a carveout for import converters.)

Make of this what you will. If you have a really good idea for what YAEMS _should_ be, then I am down to talk about it.

## The other stuff

Q: How did you make it?
- Opus 5.6 on high. 
- A thousand or so CPU hours of computational time on my own cluster validating results against openEMS, generating new PCBs, generating weird and malformed PCBs, and using them to find weird bugs so you don't have to
- I ran a lot of it on my Macbook Pro, which is also why GPU support is Metal only right now. Great for big boards. I will do CUDA eventually.

Q: Detailed docs?
- GitHub wiki, hopefully. It will eventually have all of the details about the innards of YAEMS and benchmark results/interpretations.

Q: Bug reports / suggestions?
- Open an issue. Please use best practices for issues, or I will frown and be sad reading them. If it is pertinent, use `npx -y @remdemango/yaems report {id} "{issue}"` and attach it to the ticket. Do be careful, as it may contain layout information.

Made with ❤️ in California

![A spread of the stages of a YAEMS simulation run](docs/img/copper-mesh-currents.png)
