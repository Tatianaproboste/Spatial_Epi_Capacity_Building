# 1. Overview -------------------------------------------------------------
#This practical uses a data sets extracted from the package "Outbreaks"
#that correspond to the initial information collected by the Epidemic


# 2. Load packages first ------------------------------------------------
# if the packages haven't been installed yet, run the following line to install them
# install.packages(c("outbreaks", "epicontacts", "igraph","lubridate", "tidyverse"))
library(outbreaks)
library(epicontacts)
library(igraph)
library(lubridate)
library(tidyverse)

# 3. Explore the data -----------------------------------------------------
data(mers_korea_2015)
str(mers_korea_2015)

# Linelist
str(mers_korea_2015$linelist)

# Contacts
str(mers_korea_2015$contacts)


# 4. Building the network -------------------------------------------------
#There are multiple package to build networks, including `igraph`, `sna`, and
#`statnet`. Here we will use `epicontacts`, which is designed for outbreak
#data and has a simple interface to build a network from a linelist and a
#contact list.

mers_net <- make_epicontacts(
  linelist = mers_korea_2015$linelist,
  contacts = mers_korea_2015$contacts,
  id       = "id",
  from     = "from",
  to       = "to",
  directed = TRUE
)

str(mers_net)

class(mers_net)
summary(mers_net)

#plot
plot(mers_net, selector = FALSE)

# color by sex
plot(mers_net, "sex", col_pal = spectral)

# we can also plot with other package. For example with igraph
g <- igraph::as.igraph(mers_net)   # epicontacts registers an as.igraph() method
plot(g, vertex.label = NA, vertex.size = 5, edge.arrow.size = 0.3)

# Does transmission follow attributes like sex?
# Define a color vector by mapping the 'sex' attribute to colors
sex_attr <- V(g)$sex
cols <- ifelse(sex_attr == "M", "#4FB8AE", ifelse(sex_attr == "F", "#E85D30", "#CCCCCC"))

plot(g, 
    vertex.color = cols, 
    vertex.label = NA, 
    vertex.size = 6,
    edge.arrow.size = 0.3,
    layout = layout_with_fr(g))

# Test for non-random mixing
get_pairwise(mers_net, attribute = "sex")

# Create a contingency table
sex_tab <- get_pairwise(mers_net, attribute = "sex", f = table)
sex_tab

fisher.test(sex_tab)



## Serial interval (si): how long between an infector's and infectee's onset?

si <- get_pairwise(mers_net, attribute = "dt_onset")
summary(si)

hist(
  si, col = "#4FB8AE", border = "white", nclass = 30,
  xlab = "Date of onset of symptoms",
  main = "Distribution of the serial interval"
)


# 5. Network measures -----------------------------------------------------
#Now we will used package `igraph` for network measures

g <- igraph::as.igraph(mers_net)

E(g) # edges of the graph
V(g) # Vertices or nodes, in this case the individual IDs

# Degree
out_deg <- degree(g,  mode="out") # onward transmissions per case
in_deg  <- degree(g, mode="in")    # source per case

sort(out_deg, decreasing = TRUE)[1:10]          # top 10 "spreaders"
table(out_deg)                                  # most cases infect 0; a few infect many

# Barplot
barplot(
  table(out_deg))


# Who is the biggest spreader?

top_spreader <- names(sort(out_deg, decreasing = TRUE))[1]
top_spreader # ID of the super-spreader

# filter the information from the top spreader
mers_korea_2015$linelist |> 
    filter (id==top_spreader)

# Centrality Measures
# Betweenness
# Shortest (directed or undirected) paths between nodes

betw <- betweenness(g, directed = TRUE) # for the nodes
sort(betw, decreasing = TRUE)[1:5]

# Closeness centrality of nodes
# who could reach the rest of the network fastest?

clos <- closeness(g, mode = "out", normalized = TRUE)
sort(clos, decreasing = TRUE)[1:10]

# the harmonic centrality works best for disconnected graph
h <- harmonic_centrality(g)
sort(h, decreasing = TRUE)[1:10]


#Eigenvector centrality of vertices
#In general, vertices with high eigenvector centralities are those which are connected to many other vertices which are, in turn, connected to many others (and so on). 
ei <- eigen_centrality(g, directed = TRUE)
sort(ei$vector, decreasing = TRUE)[1:10]


# 6. Visualisation --------------------------------------------------------

plot(
  g,
    # ensure betweenness and degree are explicitly matched to the vertex order
  vertex.size       = 4 + sqrt(betw[V(g)$name]),  # size = betweenness
  vertex.color      = ifelse(out_deg[V(g)$name] > 2, "#E85D30", "#4FB8AE"), # coral = superspreaders (out_deg > 2)
  vertex.label      = NA,
  edge.arrow.size   = 0.3,
  edge.color        = "#A9C7C4",
  layout            = layout_with_fr(g)
)


# 7. Community detection --------------------------------------------------
# K Core and plot

core_vals <- coreness(g, mode = "all")

# quick summary
table(core_vals)

# create palette sized to the highest core, and map cores to colours
cols <- colorRampPalette(c('#e0f3db','#43a2ca'))(max(core_vals) + 1)
vcols <- cols[core_vals + 1]

# base sizes scaled by core, then bump the max-core nodes
vsz <- 4 + core_vals * 0.5
vsz[core_vals == max(core_vals)] <- 7

# plot (compact)
plot(g,
     vertex.color = vcols,
     vertex.size = vsz,
     vertex.label = NA,
     edge.arrow.size = 0.2,
     layout = layout_with_fr(g))


# Community detection cluster louvain
communities <- cluster_louvain(as.undirected(g))
table(membership(communities))
plot(
  communities, as.undirected(g),
  vertex.label = NA, vertex.size = 6
)

# Whole-network descriptives

edge_density(g)                       # proportion of all possible links realised
mean_distance(g, directed = TRUE)     # average steps between connected cases
diameter(g, directed = TRUE)          # longest shortest path in the network
transitivity(g, type = "global")      # how often "contacts of my contacts" also link

## Assortativity: does mixing follow a pattern, e.g. by hospital?
hosp <- factor(V(g)$loc_hosp)
assortativity_nominal(g, as.integer(hosp), directed = TRUE)


# 8. Bonus ----------------------------------------------------------------

# Cross-check with the `sna` package
library(sna)

adj <- as.matrix(as_adjacency_matrix(g))

sna::gden(adj)                                       # same idea as edge_density(g)
sna::gtrans(adj)                                     # same idea as transitivity(g)
sna::centralization(adj, sna::degree, mode = "digraph") #same idea as degree(g, mode = "out")
sna::centralization(adj, sna::betweenness, mode = "digraph") #same idea as betweenness(g, directed = TRUE)


# Beautiful plots 
# A nicer plot using ggraph + tidygraph
#install.packages('ggraph', 'tidygraph')
library(ggraph)
library(tidygraph)

# Convert to a tidygraph object (node order matches igraph::V(g))
tg <- tidygraph::as_tbl_graph(g)

# Attach computed attributes (out-degree and betweenness) to nodes
tg <- tg %>%
  activate(nodes) %>%
  mutate(
    out_deg = igraph::degree(g, mode = "out")[name],
    betw = igraph::betweenness(g, directed = TRUE)[name]
  )

set.seed(42) # reproducible layout

ggraph(tg, layout = 'fr') +
  geom_edge_link(alpha = 0.6, colour = "#A9C7C4") +
  geom_node_point(aes(size = sqrt(betw) + 2, colour = as.factor(out_deg > 2))) +
  scale_colour_manual(values = c("TRUE" = "#E85D30", "FALSE" = "#4FB8AE"),
                      breaks = c("TRUE", "FALSE"),
                      labels = c("Superspreader", "Other"),
                      name = "Node type") +
  geom_node_text(aes(label = ifelse(out_deg > 2, name, NA)), repel = TRUE, size = 3) +
  guides(size = FALSE) +
  theme_graph() +
  labs(title = "Network (ggraph): size ~ betweenness, colour ~ superspreader")

## Contact from a list
# read the list file
linelist <- read.csv("./mers_korea_2015_linelist.csv") 

# make sure that dates are read as dates
linelist <- linelist %>%
  mutate(
    dt_start_exp = as.Date(dt_start_exp),
    dt_end_exp   = as.Date(dt_end_exp),
    dt_onset     = as.Date(dt_onset)
  ) 

##  build all pairs 
contact_edges <- linelist %>%
  inner_join(linelist, by = "loc_hosp", suffix = c("_a", "_b")) %>%
  mutate(diff_dt_onset = abs(as.numeric(dt_onset_a - dt_onset_b))) %>%
  filter(
    id_a < id_b,
    dt_start_exp_a <= dt_end_exp_b,
    dt_start_exp_b <= dt_end_exp_a,
    diff_dt_onset <= 30      
  ) %>%
  select(from = id_a, to = id_b, loc_hosp, diff_dt_onset)

head(contact_edges)

