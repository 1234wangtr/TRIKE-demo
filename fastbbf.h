#pragma once

int blackGrayFlip2Fast();

int blackGrayFlipFast();


void BFIterFast(char tmp_s[], char y[], int black[], int gray[], int idx1[], int idx2[], int T);

void BFMaskedIterFast(char tmp_s[], char y[], int mask[], int idx1[], int idx2[], int T);

int thresholdFast(char s[]);

void matrixMultFast(int p1[], int p2[], char err[], char res[], int r);



// new decoder

int newDecoderFast();

int thresholdNew(char s[], char ss[], int i);

void newIterFast(char tmp_s[], char y[], int idx1[],int idx2[], int T);

// our decoder

int ourDecoderFast();

int getColumnInteract();

void ourIterFast(char tmp_s[], char y[], int idx1[],int idx2[], int T,int iter);

// our new design
void tripleMatrixMultFast(int p1[], int p2[], int p3[], char err[], char res[], int r);

int tripleDecoderFast();

void tripleIterFast(char tmp_s[], char y[], int idx1[],int idx2[], int idx3[], int T, int iter);

int thresholdTriple(char y[], char s[], char ss[], int i);