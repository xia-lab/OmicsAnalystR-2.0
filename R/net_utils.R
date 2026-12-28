##################################################
## R scripts for NetworkAnalyst
## Description: biological network analysis methods
## Author: Jeff Xia, jeff.xia@mcgill.ca
###################################################


FilterBipartiNet <- function(nd.type="all", min.dgr, min.btw){

    all.nms <- V(overall.graph)$name;
    edge.mat <- as_edgelist(overall.graph);
    dgrs <- degree(overall.graph);
    nodes2rm.dgr <- nodes2rm.btw <- NULL;

    if(nd.type == "gene"){
        hit.inx <- all.nms %in% edge.mat[,1];
    }else if(nd.type=="other"){
        hit.inx <- all.nms %in% edge.mat[,2];
    }else{ # all
        hit.inx <- rep(TRUE, length(all.nms));
    }

    if(min.dgr > 0){
        rm.inx <- dgrs <= min.dgr & hit.inx;
        nodes2rm.dgr <- V(overall.graph)$name[rm.inx];
    }
    if(min.btw > 0){
        btws <- betweenness(overall.graph);
        rm.inx <- btws <= min.btw & hit.inx;
        nodes2rm.btw <- V(overall.graph)$name[rm.inx];
    }

    nodes2rm <- unique(c(nodes2rm.dgr, nodes2rm.btw));
    overall.graph <- simplify(delete_vertices(overall.graph, nodes2rm));
    current.msg <<- paste("A total of", length(nodes2rm) , "was reduced.");
    substats <- DecomposeGraph(overall.graph);
    if(!is.null(substats)){
        overall.graph <<- overall.graph;
        return(c(length(seed.genes),length(seed.proteins), vcount(overall.graph), ecount(overall.graph), length(ppi.comps), substats));
    }else{
        return(0);
    }
}

PrepareNetwork <- function(net.nm, json.nm){
   tryCatch({
      if(!exists("msg.vec")){
         msg.vec <<- vector(mode="character");
      }
      # Setup debug logging to file - use temp dir to ensure we can write
      debug_file <- file.path(tempdir(), "prepare_network_debug.log");
      write(paste(Sys.time(), "=== PrepareNetwork DEBUG START ==="), debug_file, append=TRUE);
      write(paste(Sys.time(), "Parameters: net.nm =", net.nm, ", json.nm =", json.nm), debug_file, append=TRUE);
      write(paste(Sys.time(), "Working directory:", getwd()), debug_file, append=TRUE);

      message("=== PrepareNetwork DEBUG START ===");

      # Verify network exists
      if(!exists("ppi.comps")){
         write(paste(Sys.time(), "ERROR: ppi.comps does not exist"), debug_file, append=TRUE);
         stop("ppi.comps does not exist");
      }

      write(paste(Sys.time(), "ppi.comps class:", paste(class(ppi.comps), collapse=", ")), debug_file, append=TRUE);
      write(paste(Sys.time(), "ppi.comps length:", length(ppi.comps)), debug_file, append=TRUE);
      write(paste(Sys.time(), "ppi.comps names:", paste(names(ppi.comps), collapse=", ")), debug_file, append=TRUE);
      write(paste(Sys.time(), "Requesting network:", net.nm), debug_file, append=TRUE);

      message(paste("DEBUG: ppi.comps class:", paste(class(ppi.comps), collapse=", ")));
      message(paste("DEBUG: ppi.comps length:", length(ppi.comps)));
      message(paste("DEBUG: ppi.comps names:", paste(names(ppi.comps), collapse=", ")));
      message(paste("DEBUG: Requesting network:", net.nm));

      if(is.null(ppi.comps[[net.nm]])){
         write(paste(Sys.time(), "ERROR: Network not found in ppi.comps"), debug_file, append=TRUE);
         stop(paste("Network", net.nm, "not found in ppi.comps. Available networks:", paste(names(ppi.comps), collapse=", ")));
      }

      my.ppi <- ppi.comps[[net.nm]];
      write(paste(Sys.time(), "Retrieved object class:", paste(class(my.ppi), collapse=", ")), debug_file, append=TRUE);
      write(paste(Sys.time(), "Is igraph?:", inherits(my.ppi, "igraph")), debug_file, append=TRUE);

      message(paste("DEBUG: Retrieved object class:", paste(class(my.ppi), collapse=", ")));
      message(paste("DEBUG: Is igraph?:", inherits(my.ppi, "igraph")));

      if(!inherits(my.ppi, "igraph")){
         write(paste(Sys.time(), "ERROR: Object is not an igraph!"), debug_file, append=TRUE);
         stop(paste("Object is not an igraph! Class:", paste(class(my.ppi), collapse=", ")));
      }

      write(paste(Sys.time(), "Attempting to get vertex names..."), debug_file, append=TRUE);
      message("DEBUG: Attempting to get vertex names...");
      nd.nms <- V(my.ppi)$name;
      write(paste(Sys.time(), "Number of nodes:", length(nd.nms)), debug_file, append=TRUE);
      message(paste("DEBUG: Number of nodes:", length(nd.nms)));

      # Check if this is a list-based network (OmicsNet-style) or correlation network
      write(paste(Sys.time(), "omics.net exists?:", exists("omics.net")), debug_file, append=TRUE);
      write(paste(Sys.time(), "net.info exists?:", exists("net.info")), debug_file, append=TRUE);

      message(paste("DEBUG: omics.net exists?:", exists("omics.net")));
      message(paste("DEBUG: net.info exists?:", exists("net.info")));

      if(exists("omics.net") && exists("net.info")){
         # List-based PPI network - use OmicsNet-style conversion
         write(paste(Sys.time(), "Using OmicsNet-style conversion"), debug_file, append=TRUE);
         message("DEBUG: Using OmicsNet-style conversion (my.convert.igraph)");

         if(!exists("my.convert.igraph")){
            write(paste(Sys.time(), "ERROR: my.convert.igraph not found"), debug_file, append=TRUE);
            stop("my.convert.igraph function not found. Check if utils_convertIgraph2JSON.R is loaded.");
         }

         write(paste(Sys.time(), "Calling my.convert.igraph..."), debug_file, append=TRUE);
         message(paste("DEBUG: Calling my.convert.igraph with net.nm =", net.nm, ", json.nm =", json.nm));
         # Call conversion function
         my.convert.igraph(NA, net.nm, json.nm, FALSE, 2);
         write(paste(Sys.time(), "my.convert.igraph completed"), debug_file, append=TRUE);
         message("DEBUG: my.convert.igraph completed successfully");
      }else{
         # Correlation network - use OmicsAnalyst-style conversion
         write(paste(Sys.time(), "Using OmicsAnalyst-style conversion"), debug_file, append=TRUE);
         message("DEBUG: Using OmicsAnalyst-style conversion (convertIgraph2JSON)");
         convertIgraph2JSON(net.nm, json.nm);
      }
      current.net.nm <<- net.nm;
      write(paste(Sys.time(), "PrepareNetwork SUCCESS"), debug_file, append=TRUE);
      message("=== PrepareNetwork DEBUG END - SUCCESS ===");
      return(1);
   }, error = function(e){
      debug_file <- file.path(tempdir(), "prepare_network_debug.log");
      write(paste(Sys.time(), "ERROR:", conditionMessage(e)), debug_file, append=TRUE);
      write(paste(Sys.time(), "Traceback:", paste(capture.output(traceback()), collapse="\n")), debug_file, append=TRUE);
      message(paste("ERROR in PrepareNetwork:", conditionMessage(e)));
      stop(e);
   })
}

GetNodeIDs <- function(){
    V(overall.graph)$name;
}

GetNodeNames <- function(){
    V(overall.graph)$Label;
}

GetNodeDegrees <- function(){
    degree(overall.graph);
}

GetNodeBetweenness <- function(){
    round(betweenness(overall.graph, directed=F, normalized=F), 2);
}

# for a given graph, obtain the smallest subgraphs that contain
# all the seed nodes. This is acheived by iteratively remove
# the marginal nodes (degree = 1) that are not in the seeds
GetMinConnectedGraphs <- function(max.len = 200){
    set.seed(8574);
    # first get shortest paths for all pair-wise seeds
    my.seeds <- seed.proteins;
    sd.len <- length(my.seeds);
    paths.list <-list();

    # first trim overall.graph to remove no-seed nodes of degree 1
    dgrs <- degree(overall.graph);
    keep.inx <- dgrs > 1 | (names(dgrs) %in% my.seeds);
    nodes2rm <- V(overall.graph)$name[!keep.inx];
    overall.graph <-  simplify(delete_vertices(overall.graph, nodes2rm));

    # need to restrict the operation b/c get.shortest.paths is very time consuming
    # for top max.len highest degrees
    if(sd.len > max.len){
        hit.inx <- names(dgrs) %in% my.seeds;
        sd.dgrs <- dgrs[hit.inx];
        sd.dgrs <- rev(sort(sd.dgrs));
        # need to synchronize all (seed.proteins) and top seeds (my.seeds)
        seed.proteins <- names(sd.dgrs);
        if(max.len>table(hit.inx)[["TRUE"]]){
            sd.len <-  table(hit.inx)[["TRUE"]];
        }else{
            sd.len <-  max.len;
        }
        my.seeds <- seed.proteins[1:sd.len];
        current.msg <<- paste("The minimum connected network was computed using the top", sd.len, "seed proteins in the network based on their degrees.");
    }else{
        current.msg <<- paste("The minimum connected network was computed using all seed proteins in the network.");
    }
    # now calculate the shortest paths for
    # each seed vs. all other seeds (note, to remove pairs already calculated previously)
    for(pos in 1:sd.len){
            paths.list[[pos]] <- shortest_paths(overall.graph, my.seeds[pos], seed.proteins[-(1:pos)])$vpath;
    }
    nds.inxs <- unique(unlist(paths.list));
    nodes2rm <- V(overall.graph)$name[-nds.inxs];
    g <- simplify(delete_vertices(overall.graph, nodes2rm));

    nodeList <- igraph::as_data_frame(g, "vertices");
    colnames(nodeList) <- c("Id", "Label");
    fast.write(nodeList, file="orig_node_list.csv", row.names=F);

    edgeList <- igraph::as_data_frame(g, "edges");
    edgeList <- cbind(rownames(edgeList), edgeList);
    colnames(edgeList) <- c("Id", "Source", "Target");
    fast.write(edgeList, file="orig_edge_list.csv", row.names=F);

    path.list <- NULL;
    substats <- DecomposeGraph(g);
    net.stats<<-net.stats
    if(!is.null(substats)){
        overall.graph <<- g;
        return(c(length(seed.genes),length(seed.proteins), nrow(nodeList), nrow(edgeList), length(ppi.comps), substats));
    }else{
        return(0);
    }
}

UpdateSubnetStats <- function(){
    old.nms <- names(ppi.comps);
    net.stats <- ComputeSubnetStats(ppi.comps);
    ord.inx <- order(as.numeric(net.stats[,2]), decreasing=TRUE);
    net.stats <- net.stats[ord.inx,];
    rownames(net.stats) <- old.nms[ord.inx];
    net.stats <<- net.stats;
}

# exclude nodes in current.net (networkview)
ExcludeNodes <- function(nodeids, filenm){

    nodes2rm <- strsplit(nodeids, ";")[[1]];
    current.net <- ppi.comps[[current.net.nm]];
    current.net <- delete_vertices(current.net, nodes2rm);

    # need to remove all orphan nodes
    bad.vs<-V(current.net)$name[degree(current.net) == 0];
    current.net <- delete_vertices(current.net, bad.vs);

    # return all those nodes that are removed
    nds2rm <- paste(c(bad.vs, nodes2rm), collapse="||");

    # update topo measures
    node.btw <- as.numeric(betweenness(current.net));
    node.dgr <- as.numeric(degree(current.net));
    node.exp <- as.numeric(vertex_attr(current.net, name="abundance", index = V(current.net)));
    nms <- V(current.net)$name;
    hit.inx <- match(nms, ppi.net$node.data[,1]);
    lbls <- ppi.net$node.data[hit.inx,2];

    nodes <- vector(mode="list");
    for(i in 1:length(nms)){
        nodes[[i]] <- list(
                  id=nms[i],
                  label=lbls[i],
                  degree=node.dgr[i],
                  between=node.btw[i],
                  expr = node.exp[i]
                );
    }
    # now only save the node pos to json
    require(RJSONIO);
    netData <- list(deletes=nds2rm,nodes=nodes);
    sink(filenm);
    cat(toJSON(netData));
    sink();

    ppi.comps[[current.net.nm]] <<- current.net;
    UpdateSubnetStats();

    return(filenm);
}

# exclude nodes in overall net (network builder)
ExcludeNodesOverall <- function(nodeids, id.type, vismode){
    # all convert to uniprot ID
    lines <- strsplit(nodeids, "\r|\n|\r\n")[[1]];
    lines<- sub("^[[:space:]]*(.*?)[[:space:]]*$", "\\1", lines, perl=TRUE);
    if(vismode != "network"){
        prot.anots <- convertIdToEntrez(lines, id.type);
        nodes2rm <- unique(prot.anots$accession);
    }else{
        prot.anots <- lines
        nodes2rm <- unique(lines);
    }

    # now find the overlap
    nodes2rm <- nodes2rm[nodes2rm %in% V(overall.graph)$name];
    g <- delete_vertices(overall.graph, nodes2rm);

    nodeList <- igraph::as_data_frame(g, "vertices");
    colnames(nodeList) <- c("Id", "Label");

    fast.write(nodeList, file="orig_node_list.csv", row.names=F);

    edgeList <- igraph::as_data_frame(g, "edges");
    edgeList <- cbind(rownames(edgeList), edgeList);
    colnames(edgeList) <- c("Id", "Source", "Target");
    fast.write(edgeList, file="orig_edge_list.csv", row.names=F);

    substats <- DecomposeGraph(g);
    if(!is.null(substats)){
        overall.graph <<- g;
        return(c(length(seed.genes),length(seed.proteins), nrow(nodeList), nrow(edgeList), length(ppi.comps), substats));
    }else{
        return(0);
    }
}

PrepareSubnetDownloads <- function(nm){
  g <- ppi.comps[[nm]];
  # need to update graph so that id is compound names rather than ID
  V(g)$name <- as.character(doID2LabelMapping(V(g)$name));
  saveNetworkInSIF(g, nm);
}

# A network as Cytoscape text files, zipped into <name>_sif.zip: <name>.sif (node, "pp", node) and a file per attribute of
# the nodes (.NA) and of the edges (.EA), its first line the attribute and its Java class
saveNetworkInSIF <- function(network, name){
  el <- igraph::as_edgelist(network);
  sif <- paste0(name, ".sif");
  writeLines(paste(el[, 1], rep("pp", nrow(el)), el[, 2], sep = "\t"), sif);
  one <- function(attr, v, ids, ext){
    cls <- if(is.integer(v)) "Integer" else if(is.numeric(v)) "Double" else "String";
    f <- paste0(name, "_", attr, ext);
    writeLines(c(paste0(attr, " (class=java.lang.", cls, ")"), paste(ids, "=", v)), f);
    f
  }
  edges <- paste(el[, 1], rep("(pp)", nrow(el)), el[, 2]);
  ea <- vapply(igraph::edge_attr_names(network), function(a) one(a, igraph::edge_attr(network, a), edges, ".EA"), "");
  na <- vapply(igraph::vertex_attr_names(network), function(a) one(a, igraph::vertex_attr(network, a), igraph::V(network)$name, ".NA"), "");
  zip(paste0(name, "_sif.zip"), c(sif, ea, na));
}

doID2LabelMapping <- function(entrez.vec){
    if(exists("nodeListu")){
        hit.inx <- match(entrez.vec, nodeListu[, "Id"]);
        symbols <- nodeListu[hit.inx, "Label"];

        # if not gene symbol, use id by itself
        na.inx <- is.na(symbols);
        symbols[na.inx] <- entrez.vec[na.inx];
        return(symbols);
    }else{ # network upload
        return(entrez.vec);
    }
}


SetCellCoexNumber <-function(num){
    cellCoexNumber <<- num;
}

SetDiffNetName <-function(nm){
    diffNetName <<- nm;
}

SetDiffFilter <-function(pct){
    diffPct <<- pct/10;
}

ResetNetworkSelection <- function(){
    dataSet$nets <- list();
    RegisterData(dataSet)
}

GetSelectedNetworks <- function(){
    return(names(dataSet$nets));
}

ClearNetSelection <- function(type){
    if(type %in% names(dataSet$nets)){
        inx = which( names(dataSet$nets) == type)
        #print(inx);
         dataSet$nets[[inx]] = NULL;
    }
    RegisterData(dataSet)
    return(1)
}

# === libraries
doUniprot2EntrezMapping<-function(uniprot.vec){
  db.map <-  queryGeneDB("entrez_uniprot", data.org);
  hit.inx <- match(uniprot.vec, db.map[, "accession"]);
  entrezs <- db.map[hit.inx, "gene_id"];
  mode(entrezs) <- "character";
  na.inx <- is.na(entrezs);
  entrezs[na.inx] <- uniprot.vec[na.inx];
  return(entrezs);
}

doEmblGene2EntrezMapping <- function(emblgene.vec){
  # db.path <- paste(lib.path, data.org, "/entrez_embl_gene.rds", sep="");
  # db.map <-  readRDS(db.path);
  db.map <-  queryGeneDB("entrez_embl_gene", data.org);
  hit.inx <- match(emblgene.vec, db.map[, "accession"]);
  entrezs <- db.map[hit.inx, "gene_id"];
  mode(entrezs) <- "character";
  return(entrezs);
}

doEmblProtein2EntrezMapping <- function(emblprotein.vec){
  # db.path <- paste(lib.path, data.org, "/entrez_embl_protein.rds", sep="");
  # db.map <-  readRDS(db.path);
  db.map <-  queryGeneDB("entrez_embl_protein", data.org);
  hit.inx <- match(emblprotein.vec, db.map[, "accession"]);
  entrezs <- db.map[hit.inx, "gene_id"];
  mode(entrezs) <- "character";
  return(entrezs);
}
