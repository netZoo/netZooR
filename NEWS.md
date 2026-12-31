CHANGES IN THE DEVELOPMENT VERSION (after 1.8.1)
--------------------------

    - Fix for PANDA and LIONESS in Python: with modeProcess='intersection', and with modeProcess='legacy' and
      remove_missing=FALSE, pandaPy and lionessPy wrote the data of the genes and TFs that are not in all the
      inputs over the first gene and the first TF of the network. They are now left out. Networks computed with
      these options in earlier versions change, mostly in their first gene. The default, modeProcess='union',
      was affected only by rows without a name (NA) in the expression file. panda and lioness in R are right.


CHANGES IN VERSION 1.6.1
--------------------------

    - Update: MONSTER has a wrapper function to process input
    - Update: LIONESS can use new data merging strategies ('union','intersection','legacy') as opposed to union by default


CHANGES IN VERSION 1.6.0
--------------------------

    - New method: COBRA for batch-effect correction in correlation networks
    - New method: BLOBFISH for estimating null models for gene regulatory networks
    - New method: TIGER finds transcription factor activity using a Bayesian approach


CHANGES IN VERSION 1.3.2
--------------------------

    - R implementation of SPIDER
    - R implementation of DRAGON
    - header argument in pandaPy

CHANGES IN VERSION 1.1.12
--------------------------

    - Reactivated unit tests for Ubuntu GitHub actions.
    - LIONESS can now build single-sample coexpression networks using @kshutta's implementation
    - Fix for ALPACA singleton community case (detected by @talkhanz)
    - Fix for CRANE significance test on constant modularity scores (detected by @talkhanz)
    - Improved method description by @kshutta
    - Fix for PANDA edge case when only expression is provided

