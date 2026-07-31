library(stringr)

replace_chunk_prm <- function(prm_lines, parameter, replace_by){
  
  if(!parameter %in% c("mFC", "estBo", "Fref")){
    stop("Parameter not handled by the replace_chunk_prm() function. Please check
         the change_val_prm function or bring your modification manually")
  }
  
  new_prm_lines <- prm_lines
  
  if(parameter=="mFC"){
    linestoremove <- sort(c(grep('^mFC_',prm_lines), grep('^mFC_',prm_lines)+1))
  }

  if(parameter %in% c("estBo", "Fref")){
    linestoremove <- grep(paste0("^", parameter," "), prm_lines)+seq(-1,1)
  }
  

  new_prm_lines <- c(new_prm_lines[seq(1, linestoremove[1]-1)],
                     replace_by,
                     new_prm_lines[seq(linestoremove[length(linestoremove)]+1,
                                         length(new_prm_lines))]
                     )
  
  cat("\n",
      prm_lines[linestoremove],"\n","\n",
      "has been replaced by:","\n","\n",
      replace_by)
  
  return(new_prm_lines)
  
  
}


change_val_prm <- function(prm_lines, parameter, new_val, forFG, new_val_othFG=NULL, tabfg=NULL, option=NULL){
  
  
  if(!parameter %in% c("FC_restrict", "start_manage", "reinit_pop_day", "start_manage", "targ_refA", "targ_refB",
                       "lim_ref", "whichref", "Frestart_scalar", "flagendangered", "DoSumBiomForHCR",
                       "max_co_sp", "FC_thresh", "tier", "SP_Concern","co_sp")){
    stop("Parameter not handled by the replace_chunk_prm() function. Please check
         the change_val_prm function or bring your modification manually")
  }
  
  new_prm_lines <- prm_lines
  
  if(!parameter%in%c("SP_Concern","co_sp")){
  
  if(parameter %in% c("FC_restrict", "start_manage")){
    lineswherereplace <- grep(paste0("_", parameter," "), new_prm_lines)
  }
  
  if(parameter %in% c("reinit_pop_day", "targ_refA", "targ_refB",
                      "lim_ref", "whichref", "flagendangered", "DoSumBiomForHCR",
                      "max_co_sp")){
    lineswherereplace <- grep(paste0("^", parameter," "), new_prm_lines)
  }
    
    if(parameter %in% c("Frestart_scalar")){
      lineswherereplace <- grep(paste0("^", parameter), new_prm_lines)+1
    }
    
  
  if(parameter %in% c("FC_thresh")){
    
    if(!is.null(forFG)){
      
      lineswherereplace <- grep(paste0("^", parameter, "_", forFG), new_prm_lines)+1
      
      if(!is.null(new_val_othFG)){
        
        if(!is.null(tabfg)){
        
        othFG <- tabfg$GroupType[!tabfg$GroupType %in% forFG]
        
        lineswherereplace_oth <- grep(paste0("^", parameter,  "_", othFG, collapse = "|"), new_prm_lines)+1
        
        }else{stop("Please provide the table of functional groups in the argument tabfg")}
        
      }
      
      
    }else{stop("Please provide 1 single functional group in forFG argument for which the value has to be changed")}
    
  }
  
  if(parameter %in% c("tier")){
    
    if(!is.null(forFG)){
      
      #lineswherereplace <- grep(paste0("^", parameter, forFG), new_prm_lines)
      lineswherereplace <- grep(paste0("^", parameter, forFG, collapse = "|"), new_prm_lines)
      
      if(!is.null(new_val_othFG)){
        
        if(!is.null(tabfg)){
        
        othFG <- tabfg$GroupType[!tabfg$GroupType %in% forFG]
        
        lineswherereplace_oth <- grep(paste0("^", parameter, othFG, collapse = "|"), new_prm_lines)
        
        }else{stop("Please provide the table of functional groups in the argument tabfg")}
        
      }
      
      
    
    }else{stop("Please provide 1 single functional group in forFG argument for which the value has to be changed")}
    
    
    
  }
  
  new_prm_lines[lineswherereplace] <- gsub("(?<!\\S)\\d*\\.?\\d+(?!\\S)", new_val, new_prm_lines[lineswherereplace], perl = TRUE)
  
  if(!is.null(new_val_othFG)){
    
    new_prm_lines[lineswherereplace_oth] <- gsub("(?<!\\S)\\d*\\.?\\d+(?!\\S)", new_val_othFG, new_prm_lines[lineswherereplace_oth], perl = TRUE)
    
  }
  
  
  
  }else{
    
    if(!is.null(forFG)){
    
    if(parameter=="SP_Concern"){
      
      lineswherereplace <- grep(paste0("^", parameter," "), new_prm_lines)+1
      
      valspconc <- unlist(str_split(
        new_prm_lines[lineswherereplace],
        pattern="   "
      ))
      
      valspconc[which(tabfg$GroupType %in% forFG)] <- new_val
      
      if(!is.null(new_val_othFG)){
        
        if(!is.null(tabfg)){
        
        valspconc[which(!tabfg$GroupType %in% forFG)] <- new_val_othFG
        
        }else{stop("Please provide the table of functional groups in the argument tabfg")}
        
      }

      new_prm_lines[lineswherereplace] <- paste(valspconc, collapse="    ")
      
    }
    
    if(parameter=="co_sp"){
      
      if(option=="guild"){
      
      forFGrk <- which(tabfg$GroupType %in% forFG)
      combFG <- t(sapply(seq_along(forFGrk), function(i) forFGrk[-i]))
      if(length(forFG)<=2){combFG <- t(combFG)}
      
      lineswherereplace <- grep(paste0("^", parameter, "_", forFG, collapse = "|"), new_prm_lines)+1
      
      for(i in 1:nrow(combFG)){
        
        
        if(ncol(combFG)<4){
          
          toadd <- rep(-1, 4-ncol(combFG))
          
          new_prm_lines[lineswherereplace[i]] <- paste(c(combFG[i,], toadd), collapse="   ")
          
        }else{
          
          new_prm_lines[lineswherereplace[i]] <- paste(c(combFG[i,]), collapse="   ")
          
        }
        
      }
      
      
      if(!is.null(new_val_othFG)){
        
        if(!is.null(tabfg)){
        
        othFG <- tabfg$GroupType[!tabfg$GroupType %in% forFG]
        
        lineswherereplace_oth <- grep(paste0("^", parameter, "_", othFG, collapse = "|"), new_prm_lines)+1
        
        new_prm_lines[lineswherereplace_oth] <- gsub("(?<!\\S)\\d*\\.?\\d+(?!\\S)", new_val_othFG, new_prm_lines[lineswherereplace_oth], perl = TRUE)
        
        }else{stop("Please provide the table of functional groups in the argument tabfg")}
        
        
      }
      
      }else if(option=="tier_sp"){
        
      
        forFGrk <- which(tabfg$GroupType %in% forFG)
        forcosprk <- which(tabfg$GroupType %in% new_val)
        #combFG <- t(combn(forFGrk, length(forFGrk)-1))
        
        
        lineswherereplace <- grep(paste0("^", parameter, "_", forFG, collapse = "|"), new_prm_lines)+1
        
        if(length(forcosprk)<4){
          
          toadd <- rep(-1, 4-length(forcosprk))
          
          new_prm_lines[lineswherereplace] <- paste(c(forcosprk, toadd), collapse="   ")
          
          }else{
            
            new_prm_lines[lineswherereplace] <- paste(forcosprk, collapse="   ")
            
            }
          

        if(!is.null(new_val_othFG)){
          
          if(!is.null(tabfg)){
          
          othFG <- tabfg$GroupType[!tabfg$GroupType %in% forFG]
          
          lineswherereplace_oth <- grep(paste0("^", parameter, "_", othFG, collapse = "|"), new_prm_lines)+1
          
          new_prm_lines[lineswherereplace_oth] <- gsub("(?<!\\S)\\d*\\.?\\d+(?!\\S)", new_val_othFG, new_prm_lines[lineswherereplace_oth], perl = TRUE)
          
        }else{stop("Please provide the table of functional groups in the argument tabfg")}
          
        }
        
        
      }else{
      
        stop("Please inform the 'option=' argument to identify whether the co_sp parameter is used for guild-based HCR or tier species based HCR.")
        
    }
      
      }
    
  }else{stop("Please provide 1 single functional group in forFG argument for which the value has to be changed.")}
  
}
  
  cat(prm_lines[lineswherereplace],"\n","\n",
         "has been replaced by:","\n","\n",
        new_prm_lines[lineswherereplace],"\n")
  
  if(!is.null(new_val_othFG) & parameter!="SP_Concern"){
    
    cat("\n")
    
    cat("\n", "and", "\n","\n",
        prm_lines[lineswherereplace_oth],"\n","\n",
        "has been replaced by:","\n","\n",
        new_prm_lines[lineswherereplace_oth])
    
  }
  
  return(new_prm_lines)
  
}



