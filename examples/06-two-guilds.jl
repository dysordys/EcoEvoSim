# Predator-prey coevolution: two guilds connected by trait matching.
#
# A community of two guilds, prey and predators, each evolving along its own trait
# axis. Prey with trait x have intrinsic growth rate ρ(x), which peaks at x = 0,
# and compete with one another via a Gaussian kernel of width σC. Predators with
# trait y attack prey x at a rate attack(x, y), which is largest when the two traits
# match and falls off over a distance σA. Predators convert consumed prey into
# offspring with efficiency c and die at rate d. Assuming linear functional responses:
#
#   dN_i/dt = N_i * (ρ(x_i) - Σ_j α(x_i, x_j) N_j - Σ_k attack(x_i, y_k) P_k)
#   dP_k/dt = P_k * (c * Σ_i attack(x_i, y_k) N_i - d)
#
# Guild membership is encoded as the first component of a two-dimensional trait
# vector z = [guild, trait], with guild = 0 for prey and 1 for predators. The second
# component is the evolving trait. `growthFn` and `kernelFn` then simply read off
# the guild of each species to decide which term of the model applies.
#
# The default `generateMutant` would perturb every trait component, including the
# guild label. We therefore supply a small custom mutation generator: called
# `guildPreservingMutant`. It picks a parent with probability proportional to its
# density (like the default), but only mutates the second trait component. So a
# mutant always belongs to the same guild as its parent.
#
# Starting from a single prey and a single predator, the prey branch first; the
# predators then follow suit and split into two lineages. The prey then branch again.
# The results are plotted with one panel per guild.

using EcoEvoSim, Plots


σR = 1.0 # Width of the prey growth-rate curve around its optimum at x = 0
σC = 0.3 # Width of the prey competition kernel
a0 = 1.0 # Maximum attack rate (at a perfect trait match)
σA = 0.4 # Width of the trait-matching attack kernel
c = 0.5 # Conversion efficiency of consumed prey into predators
d = 0.15 # Predator mortality rate

isPredator(z) = z[1] == 1 # Guild label: 0 = prey, 1 = predator
ρ(x) = 1 - (x / σR)^2 # Intrinsic growth rate of prey with trait x
α(x1, x2) = exp(-(x1 - x2)^2 / (2 * σC^2)) # Competition between prey
attack(x, y) = a0 * exp(-(x - y)^2 / (2 * σA^2)) # Attack rate of predator y on prey x

growthFn(z) = isPredator(z) ? -d : ρ(z[2]) # Predators: constant mortality; prey: ρ(x)

# Effect of species j on the per capita growth rate of species i:
function kernelFn(zi, zj)
    if !isPredator(zi) && !isPredator(zj)
        -α(zi[2], zj[2])
    elseif !isPredator(zi) && isPredator(zj)
        -attack(zi[2], zj[2])
    elseif isPredator(zi) && !isPredator(zj)
        c * attack(zj[2], zi[2])
    else
        0.0 # No direct interactions among predators
    end
end

# Custom mutation generator: only the second trait component (not the guild) mutates
function guildPreservingMutant(; invaderPopsize, sd)
    function(community)
        parent = weightedRandomSpecies(community)
        z = copy(traits(community, parent))
        z[2] += sd * randn()
        addSpecies(community, Species(invaderPopsize, z))
    end
end

config = EcoEvoConfig(
    ecoDyn = lotkaVolterra(growthFn, kernelFn),
    mutationGenerator = guildPreservingMutant(invaderPopsize = 0.001, sd = 0.01),
    integrationParams = IntegrationParams(
        maxTime = 1e10,
        algorithm = DynamicSS(Rodas5()),
        abstol = 1e-8,
        reltol = 1e-8
    ),
    extThreshold = 0.003
)

# We start with one prey (trait 0.2) and one predator (trait 0)
# Each row of the trait initialization matrix is [guild, trait]
initCommunity = Community([1.0, 0.1], [0.0 0.2; 1.0 0.0])
initCommunity = ecoDyn(initCommunity, config)
lineage = evolve(initCommunity, config, 3500);

# Restrict an evolutionary history to the species of guild g (0 = prey, 1 = predator)
guild(h, g) = EvoHistory(
    [removeSpecies(comm, [i for i in speciesIndices(comm) if traits(comm, i)[1] != g])
        for comm in historyList(h)]
)
pPrey = plotEvo(guild(lineage, 0.0), traitDim = 2, title = "Prey")
pPred = plotEvo(guild(lineage, 1.0), traitDim = 2, title = "Predators")
p = plot(pPrey, pPred, layout = (1, 2), size = (1200, 600))
