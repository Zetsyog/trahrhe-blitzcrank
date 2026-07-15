%{
//===--- Maxima2C/expression.y --------------------------------------------===//
//
// TRAHRHE - Computation of Trahrhe Expressions and related functions
//           Application code generation
//
//===----------------------------------------------------------------------===//
//
// The BSD 3-Clause License
//
// Copyright (c) 2019. INRIA, CNRS and University of Strasbourg
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are met:
//
// 1. Redistributions of source code must retain the above copyright notice,
//    this list of conditions and the following disclaimer.
//
// 2. Redistributions in binary form must reproduce the above copyright notice,
//    this list of conditions and the following disclaimer in the documentation
//    and/or other materials provided with the distribution.
//
// 3. Neither the name of the copyright holder nor the names of its contributors
//    may be used to endorse or promote products derived from this software
//    without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
// AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
// IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
// ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
// LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
// CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
// SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
// INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
// CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
// ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
// POSSIBILITY OF SUCH DAMAGE.
//
// Main Contributor:
//     Philippe Clauss     <clauss@unistra.fr>
//
//===----------------------------------------------------------------------===//

  #include <stdio.h>
  #include <stdlib.h>
  #include <string.h>
  #include <math.h>

  char* maxima2cfloat_concat(char*, char*);
  int yylex();
  void yyerror(char **, char const *);
%}

%parse-param {char **output_str}

%union {
  char* string;
  int value;
  int ptr;
}

%token IMAG SQRT FLOOR CEILING MOD
%token <string> ID NUMBER
%type <string> E T F G H

%left '+' '-'
%left '*' '/'
%left '^'
%left UMOINS

%destructor { if($$ != NULL) { free($$); } } ID NUMBER E T F G H

%%

axiom:
  E ';' { //printf("\n/**** C CODE ****/\n");
 	  // printf("%s",maxima2cfloat_concat(maxima2cfloat_concat("floorl(creall(",$1),")+0.00000001)"));
    *output_str = maxima2cfloat_concat(maxima2cfloat_concat(strdup("floorl(creall("),$1),strdup(")+0.00000001)"));
	  // printf("/**** END OF C CODE ****/\n");
	  // exit(0);
        }
  ;

E:  E '+' T 	  { $$=maxima2cfloat_concat(maxima2cfloat_concat($1,strdup("+")),$3); }
  | E '-' T 	  { $$=maxima2cfloat_concat(maxima2cfloat_concat($1,strdup("-")),$3); }
  | T		  { $$=$1; }
  ;
T:  T '*' F       { $$=maxima2cfloat_concat(maxima2cfloat_concat($1,strdup("*")),$3); }
  | NUMBER T    	{ $$=maxima2cfloat_concat(maxima2cfloat_concat($1,strdup("*")),$2); } 
  | T '/' F       { $$=maxima2cfloat_concat(maxima2cfloat_concat($1,strdup("/")),$3); }
  | F		  { $$=$1; }
  ;
F:  F '^' G 	  { $$=maxima2cfloat_concat(maxima2cfloat_concat(maxima2cfloat_concat( maxima2cfloat_concat(strdup("cpowl("),$1) ,strdup(",")),$3),strdup(")")); }
  | G		  { $$=$1; }
  ;
G:  G '%' NUMBER  { $$=maxima2cfloat_concat(maxima2cfloat_concat(maxima2cfloat_concat(maxima2cfloat_concat(strdup("fmodl("),$1),strdup(",")),$3),strdup(")")); }
  | MOD '(' E ',' NUMBER ')' { $$=maxima2cfloat_concat(maxima2cfloat_concat(maxima2cfloat_concat(maxima2cfloat_concat(strdup("fmodl("),$3),strdup(",")),$5),strdup(")")); }
  | H             { $$=$1; }
  ;  
H:  '-' E         { $$=maxima2cfloat_concat(strdup("-"),$2); } %prec UMOINS
  | SQRT '(' E ')' {$$=maxima2cfloat_concat(maxima2cfloat_concat(strdup("csqrtl("),$3),strdup(")")); } %prec UMOINS
  | FLOOR '(' E ')' {$$=maxima2cfloat_concat(maxima2cfloat_concat(strdup("floorl("),$3),strdup(")")); } %prec UMOINS
  | CEILING '(' E ')' {$$=maxima2cfloat_concat(maxima2cfloat_concat(strdup("ceill("),$3),strdup(")")); } %prec UMOINS
  | '(' E ')'  { $$ = maxima2cfloat_concat(maxima2cfloat_concat(strdup("("),$2),strdup(")")); }
  | ID            { $$=maxima2cfloat_concat(strdup("(long double)"),$1); }
  | NUMBER        { $$=maxima2cfloat_concat($1, strdup(".L")); }
  | IMAG          { $$=strdup("I");}
  ;

%%

char *maxima2cfloat_concat(char *s1, char *s2) {
    char *res = calloc(strlen(s1) + strlen(s2) + 1, sizeof(char));
    if (res) {
        strcpy(res, s1);
        strcat(res, s2);
    }
    free(s1);
    free(s2);
    return res;
}

void yyerror (char **out, char const *s) {
  (void) out; // Suppress unused parameter warning
  fprintf (stderr, "%s\n", s);
}
