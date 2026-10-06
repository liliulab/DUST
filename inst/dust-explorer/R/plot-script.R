plot.one.region = function(tumor, db_xref, fp.cutoff.rate=0.1, rare.mut.cutoff=3, main='', verbose=F) {
	plot.drawn = F
	mut.cdd = mut.cdd.list[[tumor]]
	mut.filtered = mut.filtered.list[[tumor]]
	sig = sel.all[which(sel.all$Cancer_Type == tumor), ]
	
	cdd.this = mut.cdd[which(mut.cdd$db_xref == db_xref), ]
	cdd.this = unique(cdd.this[, c('refseq', 'symbol', 'seq.aa', 'mut.aa.coord', 'mut.idx', 'note')])  ## still have redundant rows of the same mut.idx  ## only the first one is take during plotting.
	dim(cdd.this);  length(unique(cdd.this$mut.idx)); 
	cdd.region.target = data.frame(symbol='', refseq='', start=0, end=0, stringsAsFactors=F)
	cdd.region.refseq.aligned = data.frame(symbol='', refseq='', alignment='', stringsAsFactors=F)
	cdd.region.refseq.tb = data.frame(pos=integer(), color=character(), freq=integer(), pch=character(), stringsAsFactors=F)
	if(nrow(cdd.this) > 0) {
		ss.all = unique(cdd.this$symbol)
		if(nrow(cdd.this) > 2000) cdd.this = cdd.this[sample(1:nrow(cdd.this), 2000), ]
		cdd.region.target = data.frame(symbol=unique(cdd.this$symbol), refseq='', start=0, end=0, stringsAsFactors=F)
		if(length(which(uu == db_xref)) == 1) {  ## some CDD is not included in the sequence alignments.
			target.aligned = seq.gapped.list[[which(uu == db_xref)]] 
			mut.coord.adj = c()
			if(length(target.aligned) > 2) {  ## make sure the target.aligned has sequence alignments
				consensus.aa = target.aligned[length(target.aligned)/2 + 1];
				if(nchar(consensus.aa) == 0) {  ## sometimes the consensus sequence is empty
					seq.idx = which(nchar(target.aligned) > 0)
					seq.idx = seq.idx[which(seq.idx > length(target.aligned)/2)]  ## sometimes the consensus sequence is empty
					if(length(seq.idx) > 0) {
						consensus.aa = target.aligned[min(seq.idx)]
					}
				}
				temp.cnt = 0
				cdd.this.list = split(cdd.this, cdd.this$refseq)
				for(i in 1:length(cdd.this.list)) {
					cdd.this.sub = cdd.this.list[[i]]
					cdd.this.aa = cdd.this.sub[1, 'seq.aa']
					cdd.this.symbol = cdd.this.sub[1, 'symbol']
					cdd.this.refseq = cdd.this.sub[1, 'refseq']
					refseq.idx = grep(paste0('\\|', cdd.this.refseq, '\\|'), target.aligned)
					refseq.aligned = c()
					if(length(refseq.idx) > 0) { ## I decided not to do the alignment because those unaligned refseqs may have an aligned refseq representing the same gene.
						refseq.aligned = target.aligned[length(target.aligned)/2 + refseq.idx]
					} else {   
						temp.cnt = temp.cnt + 1
						if(temp.cnt < 50) {
							# cat(temp.cnt, '...\n'); flush.console();
							align = pwalign::pairwiseAlignment(pattern=cdd.this.aa, subject=consensus.aa, type='global')
							consensus.aligned = toString(pwalign::alignedSubject(align))
							if(consensus.aligned == consensus.aa) {
								refseq.aligned = toString(pwalign::alignedPattern(align))
								# cat(db_xref, 'vs.', cdd.this.refseq, 'alignment succeeded\n'); flush.console();
							}
						}
					}				
					if(length(refseq.aligned) > 0) {	
						cdd.region.refseq.aligned = rbind(cdd.region.refseq.aligned, c(cdd.this.symbol, cdd.this.refseq, refseq.aligned))
						for(j in 1:nrow(cdd.this.sub)) {
							one = cdd.this.sub[j, ]
							aa = gsub('-', '', refseq.aligned)
							k = which(aa == one$seq.aa)
							this.aligned = refseq.aligned[1]
							if(length(k) > 0) this.aligned = refseq.aligned[k]

							nongaps = gregexpr('[^-]', this.aligned)[[1]]
							one.coord = nongaps[one$mut.aa.coord] 
							one$mut.coord.adj = one.coord
							mut.coord.adj = rbind(mut.coord.adj, one)
						}
					} else {
						cdd.this.sub$mut.coord.adj = NA
						mut.coord.adj = rbind(mut.coord.adj, cdd.this.sub)				
					}
				}
			} else {
				mut.coord.adj = cdd.this
				mut.coord.adj$mut.coord.adj = NA
			}
			
			if(length(which(!is.na(mut.coord.adj$mut.coord.adj))) == 0) {
				agg = aggregate(mut.idx ~ refseq, data=cdd.this, 'length')
				represent = agg[which(agg$mut.idx == max(agg$mut.idx)), 'refseq']
				np.idx = grep('NP_', represent)
				if(length(np.idx) == 0) {
					represent = represent[which.min(nchar(represent))]
				} else if(length(np.idx) == 1) {
					represent = represent[np.idx]
				} else if(length(np.idx) > 1) {
					represent = represent[np.idx]
					represent = represent[which.min(nchar(represent))]
				}
				mut.coord.adj = cdd.this[which(cdd.this$refseq == represent), ]
				mut.coord.adj$mut.coord.adj = mut.coord.adj$mut.aa.coord
				cat('Warning: no alignment for', db_xref, '. A representative protein is used.\n'); flush.console()
				main = paste('#', length(ss.all), '#', main)
			}
				
			if(length(which(!is.na(mut.coord.adj$mut.coord.adj))) > 0) {
				cdd.region.target = unique(cdd.region[which(cdd.region$db_xref == db_xref & cdd.region$refseq %in% cdd.this$refseq), c('symbol', 'refseq', 'start', 'end')])
				cdd.this = merge(cdd.this, mut.coord.adj[, c('refseq', 'mut.idx', 'mut.coord.adj')], by=c('refseq', 'mut.idx'), all=F)
				mut.adj = data.frame(coord.adj=cdd.this$mut.coord.adj, mut.idx=cdd.this$mut.idx, refseq=cdd.this$refseq, stringsAsFactors=F)
				## remove redundant rows for the same mut.idx
				a = split(mut.adj, mut.adj$mut.idx)
				mut.adj = do.call(rbind, lapply(a, function(x) x[1, ]))
				mut.adj = merge(mut.adj, unique(mut.filtered[which(mut.filtered$mut.idx %in% mut.adj$mut.idx), c('mut.idx', 'type', 'symbol')]), by='mut.idx', all.x=T, all.y=F)
				mut.adj$color = ifelse(mut.adj$type %in% c('syn', 'inf_ins', 'inf_del'), 'green', ifelse(mut.adj$type == 'missense', 'blue', 'red'))	 
				tb = as.data.frame(table(mut.adj$coord.adj, mut.adj$color), stringsAsFactors=F)
				tb$Var1 = as.numeric(tb$Var1)
				tb$Var2 = factor(tb$Var2, levels=c('green', 'blue', 'red'))
				tb = tb[order(tb$Var2), ]
				tb$Var2 = as.character(tb$Var2)
				tb$pch = ifelse(tb$Var2 == 'blue', 19, ifelse(tb$Var2 == 'red', 4, 3))
				cdd.length = max(nchar(target.aligned[(length(target.aligned)/2 + 1):length(target.aligned)]))
				cdd.length = max(cdd.length, max(cdd.region.target$end - cdd.region.target$start))
				plot(tb$Var1, tb$Freq, type='h', col=tb$Var2, xlim=c(1, max(cdd.length, max(tb$Var1) + 5)), ylim=c(0, max(tb$Freq) + 5), main=paste(main, db_xref), xlab='', ylab='Frequency', las=1)
				plot.drawn = T
				note = cdd.this[1, 'note']; if(nchar(note) > 50) note = paste0(substr(note, 1, 50), '...')
				tb = tb[which(tb$Freq > 0), ]
				points(tb$Var1, tb$Freq, pch=tb$pch, col=tb$Var2)
				mtext(note)
				mtext('Position', side=1, line=2)
				ss.mut = unique(mut.adj$symbol)
				ss.missing = ss.all[which(!ss.all %in% ss.mut)]
				ss = sapply(ss.mut, function(x) if(length(which(mut.adj$symbol == x & mut.adj$type != 'syn')) < rare.mut.cutoff) paste0('(', x,')') else x)
				ss = paste(ss, collapse=' ')
				if(length(ss.missing) > 0) ss = paste0(ss, ' /', paste(ss.missing, collapse=' '), '/') 
				if(length(ss.all) > 5) {
					mtext(paste(c(paste0('[', length(ss.all), ']'), strsplit(ss, ' ')[[1]][1:5], '...'), collapse=' '), side=1, line=3)
				} else {
					mtext(paste(c(paste0('[', length(ss.all), ']'), ss), collapse=' '), side=1, line=3)
				}
				this.result = sig[which(sig$db_xref == db_xref), ]
				if(nrow(this.result) > 0) {
					label.mis = paste0('mis [', round(this.result$sel.missense, 2), ']; '); if(this.result[1, 'sig.missense'] == 1) label.mis = paste('*', label.mis);
					label.non = paste0('non [', round(this.result$sel.nonsense, 2), ']; '); if(this.result[1, 'sig.nonsense'] == 1) label.non = paste('*', label.non);
					label.mis.non = paste0('both [', round(this.result$sel.both, 2), ']'); if(this.result[1, 'sig.both'] == 1) label.mis.non = paste('*', label.mis.non);
					mtext(paste(label.mis, label.non, label.mis.non, sep=''), side=3, line=-2)
				}
				if(verbose) cat(db_xref, '...', ss, '\n')
			
				agg = aggregate(color ~ symbol + refseq, data=mut.adj, 'length')
				selected.refseq = unlist(lapply(split(agg, agg$symbol), function(x) x[which.max(x$color), 'refseq']))
				temp.1 = cdd.region.target[which(cdd.region.target$refseq %in% selected.refseq), ]
				# cdd.region.target = unique(cdd.region[which(cdd.region$db_xref == db_xref & cdd.region$refseq %in% mut.adj$refseq), c('symbol', 'refseq', 'start', 'end')])
				# temp = merge(cdd.region.target, unique(mut.adj[, c('symbol', 'refseq')]), by='refseq', all=T)  ## in case some refseq are not in cdd.region
				# temp = temp[which(temp$refseq %in% selected.refseq), ]
				# cdd.region.target = data.frame(db_xref=db_xref, refseq=temp$refseq, symbol=temp$symbol.y, start=temp$start, end=temp$end, stringsAsFactors=F)
				missing.ss = ss.all[which(!ss.all %in% temp.1$symbol)]
				if(length(missing.ss) > 0) {
					cdd.this = unique(mut.cdd[which(mut.cdd$db_xref == db_xref), c('refseq', 'symbol', 'seq.aa', 'mut.aa.coord', 'mut.idx', 'note')])
					agg = aggregate(mut.idx ~ symbol + refseq, data=cdd.this[which(cdd.this$symbol %in% missing.ss), ], 'length')
					selected.refseq = unlist(lapply(split(agg, agg$symbol), function(x) x[which.max(x$mut.idx), 'refseq']))
					temp.2 = unique(cdd.region[which(cdd.region$refseq %in% selected.refseq & cdd.region$db_xref == db_xref), c('symbol', 'refseq', 'start', 'end')])
					temp.2$refseq = ''
					temp.1 = rbind(temp.1, temp.2)
				}
				cdd.region.target = temp.1
				
				cdd.region.refseq.aligned = cdd.region.refseq.aligned[which(nchar(cdd.region.refseq.aligned$symbol) > 0), ]
				cdd.region.refseq.tb = rbind(cdd.region.refseq.tb, setNames(tb, names(cdd.region.refseq.tb)))

				tt = as.data.frame.matrix(table(mut.adj$refseq, mut.adj$type))
				tt$refseq = rownames(tt)
				cdd.region.target = merge(cdd.region.target, tt, by='refseq', all.x=T, all.y=F)				
			}
		}
		
		failed.idx = which(cdd.region.target$refseq == '')
		if(length(failed.idx) == nrow(cdd.region.target)) {
			cat('failed to plot region', db_xref, paste(unique(cdd.this$symbol), collapse=' '), '\n');
		} else if(length(failed.idx) > 0) {
			cat('missing some genes for', db_xref, paste(unique(cdd.region.target[failed.idx, 'symbol']), collapse=' '), '\n');
		}

		cdd.region.target$db_xref = db_xref
		cdd.region.target = merge(cdd.region.target, unique(anno.length[, c('symbol', 'gene.id')]), by='symbol', all.x=T, all.y=F)
		
	}
	if(!plot.drawn) {
		plot(0, type='n', xlim=c(0, 1), ylim=c(0, 1), xlab='', ylab='', xaxt='n', yaxt='n', main=paste(main, db_xref))
		text(0.5, 0.5, 'No mutation distribution is available for this domain.')
	}
	return(list(cdd.region.target, cdd.region.refseq.aligned, cdd.region.refseq.tb))
}


plot.one.gene = function(symbol, mut.agg.list, gene.cdd.aligned=NULL, gene.opt=NULL, label='') {
	anno.g = anno.length[which(anno.length$symbol == symbol), ]
	if(nrow(anno.g) == 0) {
		plot(0, xlim=c(0, 1), ylim=c(0, 1), xlab='', ylab='', main=symbol, type='n', xaxt='n', yaxt='n')
		text(0.5, 0.5, 'not found in annotation\n');
		cat('gene', symbol, 'not found in anno.g\n'); flush.console();
	} else {
		max.pos = max(anno.g$length)
		gene.id = as.character(anno.length[which(anno.length$symbol == symbol), 'gene.id'])[1]
		mut = mut.agg.list[[gene.id]]
		if(is.null(mut)) {
			plot(0, xlim=c(1, max.pos), ylim=c(0, 1), xlab='', ylab='', main=symbol, type='n', xaxt='n', yaxt='n')
			text(0.5, 0.5, 'not found in mut.agg.list\n');
			cat('gene', symbol, 'not found in mut.agg.list\n'); flush.console();
		} else {
			main = paste(symbol, label, sep=':')
			bw = 10
			
			this <- mut
			this$type = ifelse(this$type %in% c('syn', 'inf_ins', 'inf_del'), 'neutral', this$type)
			y <- max(this$cnt) + 5;
			plot(0, type='n', xlim=c(1, max.pos), ylim=c(1, y), xlab='', ylab='Frequency', main=main, cex.main=1, cex.axis=1, cex.lab=1, las=1);
			mtext('Protein Position', side=1, line=2, cex=1)
			if(!is.null(gene.cdd.aligned)) {
				for(g in 1:nrow(gene.cdd.aligned)) {
					rect(xleft=gene.cdd.aligned[g, 'start'], xright=gene.cdd.aligned[g, 'end'], ybottom=0, ytop=max(this$cnt)+5, border=NA, col=rgb(1, 0.835, 0.502, 0.2))
				}
			}

			neutral <- this[which(this$type == 'neutral'), ];
			if(nrow(neutral) > 0) {
				neutral <- aggregate(cnt ~ prot.pos, data=neutral, 'sum');
				points(x=neutral$prot.pos, y=neutral$cnt, type='h', col='green', lwd=2);
				points(x=neutral$prot.pos, y=neutral$cnt, pch=3, col='green');
			}
			missense <-  this[which(this$type == 'missense'), ];
			if(nrow(missense) > 0) {
				missense <- aggregate(cnt ~ prot.pos, data=missense, 'sum');
				points(x=missense$prot.pos, y=missense$cnt, type='h', col='blue', lwd=2);
				points(x=missense$prot.pos, y=missense$cnt, pch=19, col='blue');
			}
			nonsense <- this[which(this$type %in% c('nonsense', 'fs_del', 'fs_ins')), ];
			if(nrow(nonsense) > 0) {
				nonsense <- aggregate(cnt ~ prot.pos, data=nonsense, 'sum');
				points(x=nonsense$prot.pos, y=nonsense$cnt, type='h', col='red', lwd=2);
				points(x=nonsense$prot.pos, y=nonsense$cnt, pch=4, col='red');
			}
			
			if(!is.null(gene.opt) && nrow(gene.opt) > 0) {
				this.opt = gene.opt[which(gene.opt$symbol == symbol), ]
				if(nrow(this.opt) > 0) {
					label.mis = paste0('mis [', round(this.opt$max.missense, 2), ']; '); 
					label.non = paste0('non [', round(this.opt$max.nonsense, 2), ']; '); 
					label.mis.non = paste0('both [', round(this.opt$max.prot, 2), ']'); 
					mtext(paste(label.mis, label.non, label.mis.non, sep=''), side=3, line=-2)
				}
			}
		}
	}
}


plot.genes = function(tumor, genes.aligned) {
	genes = genes.aligned[[1]]
	if(nrow(genes) == 0) {
		cat('No gene to plot.\n'); flush.console();
	} else {
		# temp = genes[, which(colnames(genes) %in% c('fs_del', 'fs_ins', 'inf_del', 'inf_ins', 'missense', 'nonsense', 'syn'))]
		# genes.sub = genes[which(rowSums(temp) > 3), ]
		genes.sub = genes
		n = length(unique(genes.sub$symbol))
		if(n > 0) {
			par(mfrow=c(ceiling(n / 3), 3))
			for(g in unique(genes.sub$symbol)) {
				plot.one.gene(g, mut.agg.list.list[[tumor]], genes.sub[which(genes.sub$symbol == g), ], gust.opt[which(gust.opt$tumor == tumor), ], label='')
			}
		}
	}
}


plot.alignment = function(genes.aligned, block_width=100, sequence_cex=0.8, mutation_cex=1) {

	genes = genes.aligned[[1]]
	alignment_data = genes.aligned[[2]]
	mutation_data = genes.aligned[[3]]

	if(is.data.frame(genes) && "refseq" %in% names(genes) &&
		is.data.frame(alignment_data) && "refseq" %in% names(alignment_data)) {
		alignment_data = alignment_data[which(alignment_data$refseq %in% genes$refseq), , drop=F]
	}
	if(!is.data.frame(alignment_data) || nrow(alignment_data) == 0 ||
		!"alignment" %in% names(alignment_data)) {
		plot.new()
		text(0.02, 0.5, 'No sequence alignment is available for this domain.', adj=0, col='black')
		return(invisible(NULL))
	}

	alignment_data$alignment = as.character(alignment_data$alignment)
	mutation_data$pos = as.integer(as.character(mutation_data$pos))
	mutation_data$pch = as.integer(as.character(mutation_data$pch))
	sequence_labels <- paste0(alignment_data$symbol, " (", alignment_data$refseq, ")")
	alignment_length <- suppressWarnings(max(nchar(alignment_data$alignment), na.rm=T))
	if(!is.finite(alignment_length) || alignment_length < 1) {
		plot.new()
		text(0.02, 0.5, 'No sequence alignment is available for this domain.', adj=0, col='black')
		return(invisible(NULL))
	}

	number_sequences <- nrow(alignment_data)
	number_blocks <- ceiling(alignment_length / block_width)

	# Allocate only the rows needed for each block.
	rows_per_block <- number_sequences + 3
	total_height <- number_blocks * rows_per_block

	# Leave sufficient space on the left for sequence labels.
	longest_label <- max(nchar(sequence_labels))
	left_limit <- -max(15, longest_label + 2)

	old_par <- par(mar=c(0, 0, 0, 0), family="mono", xpd=NA, fg='black', col='black')
	on.exit(par(old_par))

	plot(
		NA,
		xlim=c(left_limit, block_width + 2),
		ylim=c(1, total_height),
		type="n",
		axes=F,
		xlab="",
		ylab="",
		xaxs="i",
		yaxs="i"
	)

	# Use the same character-center coordinates for residues, position labels,
	# and mutation symbols so their alignment cannot drift across a block.
	sequence_start <- 1
	character_width <- strwidth("M", units="user", cex=sequence_cex)
	character_center <- function(local_position) {
		sequence_start + (local_position - 1) * character_width + character_width / 2
	}

	for (block_index in seq_len(number_blocks)) {
		block_start <- (block_index - 1L) * block_width + 1L
		block_end <- min(block_index * block_width, alignment_length)
		block_top <- total_height - (block_index - 1L) * rows_per_block - 0.5

		# Display the block boundaries and every tenth position.
		first_ten <- ceiling(block_start / 10) * 10
		ten_positions <- if(first_ten <= block_end) seq(first_ten, block_end, by=10) else integer(0)
		position_labels <- unique(c(block_start, ten_positions, block_end))
		position_labels <- position_labels[position_labels >= block_start & position_labels <= block_end]
		local_label_positions <- position_labels - block_start + 1L
		text(
			x=character_center(local_label_positions),
			y=block_top,
			labels=position_labels,
			cex=0.75,
			col='black'
		)

		for (sequence_index in seq_len(number_sequences)) {
			sequence_y <- block_top - sequence_index
			sequence_block <- substr(alignment_data$alignment[sequence_index], block_start, block_end)
			residues <- strsplit(sequence_block, "")[[1]]

			text(
				x=0,
				y=sequence_y,
				labels=sequence_labels[sequence_index],
				adj=1,
				cex=sequence_cex,
				col='black'
			)
			text(
				x=character_center(seq_along(residues)),
				y=sequence_y,
				labels=residues,
				cex=sequence_cex,
				col='black'
			)
		}

		mutations_in_block <- mutation_data[
			!is.na(mutation_data$pos) &
				mutation_data$pos >= block_start &
				mutation_data$pos <= block_end,
			,
			drop=F
		]
		if (nrow(mutations_in_block) > 0) {
			local_mutation_positions <- mutations_in_block$pos - block_start + 1L
			mutation_x <- character_center(local_mutation_positions)
			mutation_y <- rep(block_top - number_sequences - 1, nrow(mutations_in_block))
			points(
				x=mutation_x,
				y=mutation_y,
				col=mutations_in_block$color,
				pch=mutations_in_block$pch,
				cex=mutation_cex
			)
		}
	}
}


plot.count.bar = function(x.df, color='#4682B4') {
	if(nrow(x.df) > 0) {
		agg = aggregate(CDD_XRef ~ Cancer_Type, data=x.df, 'length')
		agg = agg[order(agg$CDD_XRef), ]
		old = par(mar = c(3.7, 4.2, 0.5, 1), mgp = c(2.2, 0.55, 0))
		on.exit(par(old))
		if((max(agg$CDD_XRef) / min(agg$CDD_XRef)) > 50) {
			barplot(agg$CDD_XRef, horiz=TRUE, las=1, border=NA, names.arg=agg$Cancer_Type, col=color, cex.axis=0.8, cex.names=min(0.5, 20/nrow(agg)), log='x')
			mtext("Distinct domains (log scale)", side = 1, line = 1.8)
		} else {
			barplot(agg$CDD_XRef, horiz=TRUE, las=1, border=NA, names.arg=agg$Cancer_Type, col=color, cex.axis=0.8, cex.names=min(0.5, 20/nrow(agg)))
			mtext("Distinct domains", side = 1, line = 1.8)
		}
	}
}


plot.stacked.bar = function(x.df, sample.cnt.df, color="#4682B4") {
	sel.list = split(x.df, x.df$Cancer_Type)
	pcts = c(0, .05, seq(.1, .5, .1))
	sig.cnt = c()
	for(i in 1:length(sel.list)) {
		sel = sel.list[[i]]
		nns = pcts * sample.cnt.df[which(sample.cnt.df$tumor == names(sel.list)[i]), 'sample.cnt']
		nns = ifelse(nns < 6, 6, nns)
		sig.cnt.n = unlist(lapply(nns, function(n) length(which((sel$Cnt_Missense + sel$Cnt_Truncating) > n)))) 
		sig.cnt = rbind(sig.cnt, sig.cnt.n)		
	}
	colnames(sig.cnt) = paste0('sig.cnt.', pcts)
	cnt.df = data.frame(tumor=names(sel.list), sig.cnt, stringsAsFactors=F)	
	cnt.df = cnt.df[order(cnt.df$sig.cnt.0), ]

	## stacked bar plot !!! Figure 3A
	cnt.df.long = reshape(cnt.df, varying=paste0('sig.cnt.', pcts), v.names='sig.cnt.sub', timevar='threshold', times=pcts, idvar='tumor', direction='long')
	tumor.order = cnt.df$tumor[order(cnt.df$sig.cnt.0)]
	cnt.df$tumor = factor(cnt.df$tumor, levels=tumor.order)
	cnt.df.long$tumor = factor(cnt.df.long$tumor, levels=tumor.order)
	
	blue.colors = c('#E9F3FE', '#BED4EB', '#93B5DA', '#6A96C5', '#4178B0', '#215F9A', '#113C65')
	names(blue.colors) = pcts
	pct.labels = c('>0%', '>5%', '>10%', '>20%', '>30%', '>40%', '>50%')
	
	ggplot(cnt.df.long[which(cnt.df.long$sig.cnt.sub > 0), ], aes(x=tumor, y=sig.cnt.sub+0.2, fill=factor(threshold))) + geom_bar(stat="identity", position='identity') + labs(x="Tumor Type", y="Domain Count (log scale)") + scale_fill_manual(labels=pct.labels, values=blue.colors, name="  Mutation\nOccurrence") + theme_minimal(base_size=10) + theme(panel.grid=element_blank(), axis.text.x=element_text(size=10, angle=90, vjust=0.5, hjust=1), axis.line=element_line(color='black', linewidth=0.6), axis.ticks.y=element_line(color="black")) + geom_text(aes(label=sig.cnt.sub, color=rev(factor(threshold))), position = position_identity(), vjust=1, size=3) + scale_color_manual(labels=pct.labels, values=blue.colors, guide='none') + scale_y_continuous(trans='log2', breaks=c(0, 2^(1:11))+0.2, labels=c(1, 2^(1:11))) + theme(legend.position=c(0.02, 0.98), legend.justification=c(0, 1))
	## Y-axis log scale is not displayed correctly, which is a known issue with stacked barplot.
}


plot.upset = function(x.df, color = "#6A96C5", n=30) {
	required <- c("Cancer_Type", "CDD_XRef", "CD_Name", "Note")
	stopifnot(all(required %in% names(x.df)))
	
	dat <- as.data.frame(x.df[, required, drop = FALSE])
	dat[] <- lapply(dat, function(x) {
		x <- as.character(x)
		x[is.na(x)] <- ""
		trimws(x)
	})
	dat <- dat[nzchar(dat$CDD_XRef) & nzchar(dat$Cancer_Type), , drop = FALSE]
	if (!nrow(dat)) {
		grid.newpage()
		grid.text("No domains match the current filters.")
		return(invisible(NULL))
	}

	# Keep CDD identifiers as identities; shorten only the displayed labels.
	domain_labels <- vapply(split(dat, dat$CDD_XRef), function(d) {
		candidates <- c(d$CD_Name, d$Note, d$CDD_XRef)
		substr(candidates[nzchar(candidates)][1L], 1L, 15L)
	}, character(1))

	# Rows = domains; columns = tumor types. Repeated pairs count once.
	mat <- unclass(table(dat$CDD_XRef, dat$Cancer_Type))
	mat[mat > 0] <- 1L
	keep <- head(order(-rowSums(mat), rownames(mat)), n)
	mat <- mat[keep, , drop = FALSE]
	mat <- mat[, order(-colSums(mat), colnames(mat)), drop = FALSE]
	tumor_breadth <- rowSums(mat)
	domain_count <- colSums(mat)

	top_ha <- HeatmapAnnotation("Domain Count"=anno_barplot(domain_count, border=F,	gp=gpar(col=NA, fill = color), height=unit(1.5, "cm")), show_annotation_name=F)
	ticks <- pretty(c(0, max(tumor_breadth)), n = 3)
	ticks <- ticks[ticks >= 0 & ticks <= max(tumor_breadth) & ticks == floor(ticks)]
	
	left_ha <- rowAnnotation("Tumor\nBreadth" = anno_barplot(-tumor_breadth, border = FALSE, gp =  gpar(col = NA, fill = color), width =  unit(1.8, "cm"), axis_param = list(side = "top", at = -rev(ticks), labels = rev(ticks), labels_rot = 0)),
		annotation_name_side = "top",
		annotation_name_gp =  gpar(fontsize = 8)
	)

	old_title_padding <- ht_opt("TITLE_PADDING")
	on.exit({
		if (is.null(old_title_padding)) ht_opt["TITLE_PADDING"]$reset(calling_ns = globalenv())
		else ht_opt(TITLE_PADDING = old_title_padding)
	}, add = TRUE)
	ht_opt(TITLE_PADDING = grid::unit(c(1, 1), "points"))

  ht <- Heatmap(mat, name = "Selection",
		column_title = "Domain Count",
		column_title_side = "top",
		column_title_gp = grid::gpar(fontsize = 9),
		col = c("0" = "white", "1" = "white"),
		rect_gp =  gpar(col = NA),
		cluster_rows = FALSE, cluster_columns = FALSE,
		row_order = seq_len(nrow(mat)),
		column_order = seq_len(ncol(mat)),
		show_row_names = TRUE,
		row_labels = unname(domain_labels[rownames(mat)]),
		row_names_side = "left",
		row_names_gp =  gpar(fontsize = 7),
		show_column_names = TRUE,
		column_labels = colnames(mat),
		column_names_rot = 90,
		column_names_gp =  gpar(fontsize = 7),
		left_annotation = left_ha, top_annotation = top_ha,
		show_heatmap_legend = FALSE,
		layer_fun = function(j, i, x, y, w, h, fill) {
			active <- mat[cbind(i, j)] == 1L
			 grid.points(x, y, pch = 16, size =  unit(1.8, "mm"),	gp =  gpar(col = "grey85")	)
			# Connect tumor types within each domain row.
			for (r in unique(i)) {
				idx <- which(i == r & active)
				if (length(idx) > 1L) {
					grid.lines(x =  unit.c(min(x[idx]), max(x[idx])), y =  unit.c(y[idx][1L], y[idx][1L]), gp =  gpar(col = color, lwd = 1))
				}
			}
			grid.points(x[active], y[active], pch = 16,	size =  unit(2.5, "mm"), gp = gpar(col = '#215F9A'))
		}
	)
	
	draw(ht)
}


plot.upset.rotate = function(x.df, color="#6A96C5") {
	## x.df has four columns: 'Cancer_Type', 'CDD_XRef', 'CD_Name', and 'Note'
	x.df = x.df[, c('Cancer_Type', 'CDD_XRef', 'CD_Name', 'Note')]
	x.df[is.na(x.df)] = ''
	x.df$CD_Name = ifelse(x.df$CD_Name == '', substr(x.df$Note, 1, 15), substr(x.df$CD_Name, 1, 15))
	x.df$sig = 1
	x.df.wide = reshape(x.df, idvar=c('CDD_XRef', 'CD_Name'), timevar='Cancer_Type', direction='wide', drop='Note')
	x.df.wide [is.na(x.df.wide)] = 0
	us = x.df.wide
	colnames(us) = gsub('sig.', '', colnames(us))
	ss = rowSums(us[, -c(1:2), drop=F])
	if(length(ss) > 30) {
		us = us[which(rank(-ss) < 31), ]
	}

	cdd_names = us$CD_Name
	mat = as.matrix(us[, -c(1:2), drop=F])
	mode(mat) = "numeric"

	# Set sizes
	set_sizes = colSums(mat)
	row_ord <- order(set_sizes, decreasing = TRUE)
	mat <- mat[, row_ord, drop=F]
	set_sizes <- set_sizes[row_ord]
	tumor_names <- colnames(mat)

	# CDD frequencies across tumor types
	cdd_freq <- rowSums(mat)

	# # Collapse identical combinations
	# comb <- apply(mat, 1, paste0, collapse = "")
	# uniq_comb <- unique(comb)
	# cmb <- do.call(rbind, strsplit(uniq_comb, ""))
	# cmb <- matrix(as.numeric(cmb), nrow=length(uniq_comb), byrow=F)
	# colnames(cmb) <- tumor_names
	# # rows = tumor types, cols = combinations
	# upset_mat <- t(cmb)
	
	upset_mat = t(mat)

	# Top panel values
	# comb_gene_freq <- sapply(uniq_comb, function(x) { idx <- which(comb == x); mean(cdd_freq[idx]) })
	comb_gene_freq = cdd_freq

	# Labels for top bars
	# top_labels <- sapply(uniq_comb, function(x) { idx <- which(comb == x); paste(cdd_names[idx], collapse = ";") })
	top_labels = cdd_names

	# Order combinations
	col_ord <- order(comb_gene_freq, decreasing=T)
	upset_mat <- upset_mat[, col_ord, drop=F]
	comb_gene_freq <- comb_gene_freq[col_ord]
	top_labels <- top_labels[col_ord]

	# Top annotation
	top_ha <- HeatmapAnnotation( "Tumor \nBreadth"=anno_barplot(comb_gene_freq, gp=gpar(col=color, fill=color), border=F, height = unit(1.5, "cm")), annotation_name_side = "left", annotation_name_gp = gpar(fontsize = 9))

	# Left annotation
	left_ha <- rowAnnotation("Set \nSize"=anno_barplot(-set_sizes, gp=gpar(col=color, fill=color), border=F, width = unit(2, "cm"), axis_param =list(side="top", at=seq(0, -(max(set_sizes)+1), -5), labels=seq(0, max(set_sizes)+1, 5), labels_rot = 0), annotation_name_rot=0),
	 Tumor = anno_text(tumor_names, just = "left", location = unit(0, "npc"), gp = gpar(fontsize = 6)),
	 annotation_name_side = "top", annotation_name_gp = gpar(fontsize = 9),
	 gap = unit(c(2, 6), "mm"))

	# Heatmap body
	ht <- Heatmap(upset_mat, name = "Selection", 
	  col = c("0"="white", "1"="white"), 
	  rect_gp=gpar(col=NA), 
	  cluster_rows=F,cluster_columns=F, 
	  row_order=seq_len(nrow(upset_mat)),
	  # show gene labels on top
	  show_column_names = TRUE,
	  column_labels = top_labels,
	  column_names_rot = 90,
	  column_names_gp = gpar(fontsize = 7),
	  # hide default row names
	  show_row_names = FALSE,
	  left_annotation = left_ha,
	  top_annotation = top_ha,
	  width = unit(ncol(upset_mat) * 4, "mm"),
	  height = unit(nrow(upset_mat) * 2, 'mm'),
	  show_heatmap_legend = F,
	  # Draw dots
	  cell_fun = function(j, i, x, y, w, h, fill) {
		# background grey dots
		grid.points(x, y, pch = 16, size = unit(1.8, "mm"), gp = gpar(col = "grey85"))
		# active black dots
		if(upset_mat[i, j] == 1) {
		  grid.points(x, y, pch = 16, size = unit(2.5, "mm"), gp = gpar(col = '#215F9A'))
		}
	  },

	  # Draw connecting lines
	  layer_fun = function(j, i, x, y, w, h, fill) {
		cols <- unique(j)
		for(col in cols) {
		  idx <- which(j == col)
		  active <- idx[upset_mat[i[idx], col] == 1]
		  if(length(active) > 1) {
			yy <- y[active]
			grid.lines(x = unit.c(x[active][1], x[active][1]), y = unit.c(min(yy), max(yy)), gp = gpar(col = color, lwd = 1))
		  }
		}
	  }
	)

	# Draw
	draw(ht)
}	


plot.antiquity.heatmap <- function(counts, y_title, fill_title, color, label_size) {
  totals <- colSums(counts)
  percent <- 100 * sweep(counts, 2, replace(totals, totals == 0, NA_real_), "/")
  plot_df <- as.data.frame(as.table(counts), responseName = "Count")
  names(plot_df)[1:2] <- c("Antiquity", "Group")
  plot_df$Percent <- as.vector(percent)
  x_labels <- rownames(counts)
  y_labels <- rev(colnames(counts))
  # Use numeric cell centers so Shiny reports clicks in tile coordinates.
  plot_df$tile_x <- match(plot_df$Antiquity, x_labels)
  plot_df$tile_y <- match(plot_df$Group, y_labels)
  plot_df$Label <- ifelse(is.na(plot_df$Percent), paste0(plot_df$Count, "\n(\u2014)"),
                          sprintf("%d\n(%.1f%%)", plot_df$Count, plot_df$Percent))
  plot_df$Label_Color <- ifelse(!is.na(plot_df$Percent) & plot_df$Percent >= 70,
                                "white", "#173b57")

  ggplot(plot_df, aes(x = tile_x, y = tile_y)) +
    geom_tile(aes(fill = Percent), width = 1, height = 1, color = "white", linewidth = 0.6) +
    geom_text(aes(label = Label, color = Label_Color), size = label_size) +
    scale_color_identity() +
    scale_fill_gradient(
      low = "#f1f6fb", high = color, na.value = "grey90",
      limits = c(0, 100), breaks = seq(0, 100, 25),
	  guide = 'none',
      labels = function(x) paste0(x, "%"), name = fill_title
    ) +
    scale_x_continuous(position = "top", breaks = seq_along(x_labels),
                       labels = sub(" ", "\n", x_labels, fixed = TRUE),
                       expand = expansion(mult = 0)) +
    scale_y_continuous(breaks = seq_along(y_labels), labels = y_labels,
                       expand = expansion(mult = 0)) +
    labs(x = NULL, y = y_title) +
    theme_minimal(base_size = 12) +
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(margin = margin(b = 6)))
}

plot.heatmap.overall <- function(x.df, color = "#326a94") {
  counts <- table(x.df$Antiquity, x.df$Group)
  plot.antiquity.heatmap(counts, "Overall", "Percentage", color, 3.6)
}

plot.heatmap.by.freq <- function(x.df, color = "#326a94") {
  counts <- table(x.df$Antiquity, x.df$Group)
  plot.antiquity.heatmap(counts, "Fraction of tumors harboring mutations",
                    "Within-frequency-group\npercentage", color, 3.6)
}

plot.heatmap.by.type <- function(x.df, color = "#326a94") {
  counts <- table(x.df$Antiquity, x.df$Group)
  plot.antiquity.heatmap(counts, "Cancer type", "Within-cancer-type\npercentage", color, 2.8)
}

# plot.heatmap = function(x.df, color="#4682B4") {
	# tb = table(x.df$Antiquity)
	# counts <- as.matrix(tb)
	# totals <- colSums(counts)
	# percent <- 100 * sweep(counts, 2, replace(totals, totals == 0, NA), "/")

	# # Convert to long format for ggplot2.
	# plot_df <- data.frame(Antiquity=rownames(counts), Count=counts, Percent=percent, stringsAsFactors=F)
	# plot_df$Antiquity <- factor(plot_df$Antiquity, levels=c("Root", "Cellular organisms", "Eukaryota", "Metazoa", "Vertebrata", "Mammalia", "Primates"))
	# plot_df$Label <- ifelse(is.na(plot_df$Percent), paste0(plot_df$Count, "\n(\u2014)"), sprintf("%d\n(%.1f%%)", plot_df$Count, plot_df$Percent))
	# plot_df$Label_Color <- ifelse(!is.na(plot_df$Percent) & plot_df$Percent >= 60, "white", "#173b57")
	# rownames(plot_df) = NULL
	# plot_df = plot_df[order(plot_df$Antiquity), ]

	# ggplot(plot_df, aes(x = Antiquity, y = 1)) +
	  # geom_tile(aes(fill = Percent), color = "white", linewidth = 0.6) +
	  # geom_text(aes(label = Label, color = Label_Color), size = 3.6) +
	  # scale_color_identity() +
	  # scale_fill_gradient(
		# low = "#f1f6fb", high = "#326a94", na.value = "grey90",
		# limits = c(0, 100), breaks = seq(0, 100, 25),
		# guide = 'none'
	  # ) +
	  # scale_x_discrete(position = "top") +
	  # scale_y_continuous(expand = c(0, 0)) +
	  # labs(x=NULL, y = NULL) +
	  # theme_minimal(base_size = 12) +
	  # theme(
		# panel.grid = element_blank(),
		# axis.text.x = element_text(margin = margin(b = 6)),
		# axis.text.y = element_blank()
	  # )	
# }


# plot.heatmap.by.freq = function(x.df,  color="#4682B4") {
	# x.df$Frac.group = cut(x.df$Frac_Tumors, breaks=c(0, .05, .1, .2, 1))
	# tb = table(x.df$Antiquity, x.df$Frac.group)

	# counts <- as.matrix(tb)
	# totals <- colSums(counts)
	# percent <- 100 * sweep(counts, 2, replace(totals, totals == 0, NA), "/")

	# # Convert to long format for ggplot2.
	# plot_df <- as.data.frame(as.table(counts), responseName = "Count")
	# names(plot_df)[1:2] <- c("Antiquity", "Frac_group")
	# plot_df$Percent <- as.vector(percent)
	# plot_df$Antiquity <- factor(plot_df$Antiquity, levels=c("Root", "Cellular organisms", "Eukaryota", "Metazoa", "Vertebrata", "Mammalia", "Primates"))
	# plot_df$Frac_group <- factor(plot_df$Frac_group, levels = colnames(counts))
	# plot_df$Label <- ifelse(is.na(plot_df$Percent), paste0(plot_df$Count, "\n(\u2014)"), sprintf("%d\n(%.1f%%)", plot_df$Count, plot_df$Percent))
	# plot_df$Label_Color <- ifelse(!is.na(plot_df$Percent) & plot_df$Percent >= 60, "white", "#173b57")

	# ggplot(plot_df, aes(x = Antiquity, y = Frac_group)) +
	  # geom_tile(aes(fill = Percent), color = "white", linewidth = 0.6) +
	  # geom_text(aes(label = Label, color = Label_Color), size = 3.6) +
	  # scale_color_identity() +
	  # scale_fill_gradient(
		# low = "#f1f6fb", high = "#326a94", na.value = "grey90",
		# limits = c(0, 100), breaks = seq(0, 100, 25),
		# guide = 'none'
		# # labels = function(x) paste0(x, "%"),
		# # name = "Within-frequency-group\nPercentage"
	  # ) +
	  # scale_x_discrete(position = "top") +
	  # labs(x=NULL, y = "Fraction of tumors harboring mutations") +
	  # theme_minimal(base_size = 12) +
	  # theme(
		# panel.grid = element_blank(),
		# axis.text.x = element_text(margin = margin(b = 6))
	  # )	
# }


# plot.heatmap.by.type = function(x.df,  color="#4682B4") {
	# tb = table(x.df$Antiquity, x.df$Cancer_Type)

	# counts <- as.matrix(tb)
	# totals <- colSums(counts)
	# percent <- 100 * sweep(counts, 2, replace(totals, totals == 0, NA), "/")

	# # Convert to long format for ggplot2.
	# plot_df <- as.data.frame(as.table(counts), responseName = "Count")
	# names(plot_df)[1:2] <- c("Antiquity", "Cancer_Type")
	# plot_df$Percent <- as.vector(percent)
	# plot_df$Antiquity <- factor(plot_df$Antiquity, levels=c("Root", "Cellular organisms", "Eukaryota", "Metazoa", "Vertebrata", "Mammalia", "Primates"))
	# plot_df$Label <- ifelse(is.na(plot_df$Percent), paste0(plot_df$Count, "\n(\u2014)"), sprintf("%d\n(%.1f%%)", plot_df$Count, plot_df$Percent))
	# plot_df$Label_Color <- ifelse(!is.na(plot_df$Percent) & plot_df$Percent >= 60, "white", "#173b57")

	# ggplot(plot_df, aes(x = Antiquity, y = Cancer_Type)) +
	  # geom_tile(aes(fill = Percent), color = "white", linewidth = 0.6) +
	  # geom_text(aes(label = Label, color = Label_Color), size = 2.6) +
	  # scale_color_identity() +
	  # scale_fill_gradient(
		# low = "#f1f6fb", high = "#326a94", na.value = "grey90",
		# limits = c(0, 100), breaks = seq(0, 100, 25),
		# guide = 'none'
		# # labels = function(x) paste0(x, "%"),
		# # name = "Within-cancer-type\nPercentage"
	  # ) +
	  # scale_x_discrete(position = "top") +
	  # labs(x=NULL, y = "Fraction of tumors harboring mutations") +
	  # theme_minimal(base_size = 12) +
	  # theme(
		# panel.grid = element_blank(),
		# axis.text.x = element_text(margin = margin(b = 6))
	  # )	
# }
