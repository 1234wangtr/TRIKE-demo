#include "fastbbf.h"
#include "util.h"

#include <iostream>
#include <fstream>

#include <omp.h>

using namespace std;

int tmp_iter = 0;

int print_upc = 0;

/*
what is matrix be like?

p1[0]	p1[r-1]	...	...	p1[1]	p2[0]	p2[r-1]	...	...	p2[1]
p1[1]	p1[0]					p2[1]
p1[2]	p1[1]					p2[2]
...
...
...
p1[r-1]	p1[r-2]	...	...	p1[0]	p2[r-1]

*/

const int dbg_err_num = 0;

void tripleMatrixMultFast(int p1[], int p2[], int p3[], char err[], char res[], int r){
	for (int i = 0; i < r; i++) {
		int sum = 0;
		int bg1 = 0, bg2 = 0, bg3 = 0;
		
		while (p1[bg1]!=-1) {
			if (err[(r-p1[bg1] + i) % r])sum++;
			bg1++;
		}
		while (p2[bg2] != -1) {
			if (err[r+(r-p2[bg2] + i) % r])sum++;
			bg2++;
		}
		while (p3[bg3] != -1) {
			if (err[2*r+(r-p3[bg3] + i) % r])sum++;
			bg3++;
		}
		res[i] = sum % 2;
	}

}

void matrixMultFast(int p1[], int p2[], char err[], char res[], int r) {
	// mult the matrix by p1,p2  and  err   -> store in res
	//int nThreads = 4;
        	//omp_set_num_threads( nThreads );
	//#pragma omp parallel for
	//for(int i=0;i<100;i++){
	//	//res[i]=0;
	//}
	
	//#pragma omp parallel for // shared(p1,p2,err,res) firstprivate(r) private(i)
	for (int i = 0; i < r; i++) {
		int sum = 0;
		int bg1 = 0, bg2 = 0;
		
		while (p1[bg1]!=-1) {
			if (err[(r-p1[bg1] + i) % r])sum++;
			bg1++;
		}
		while (p2[bg2] != -1) {
			if (err[r+(r-p2[bg2] + i) % r])sum++;
			bg2++;
		}
		res[i] = sum % 2;
	}
}

void BFIterFast(char tmp_s[], char y[], int black[], int gray[],int idx1[],int idx2[], int T) {
	/*
		idx1[0] = first element a0  s.t. poly1[a0]=1
		idx1[1] -> poly1[idx[1]]=1
		...
		idx1[v-1] -> poly1[idx1[v-1]]=1
		idx1[v] = -1
	*/

	//dbg
	int eNum = 0;
	for (int i = 0; i < n; i++) {
		if (y[i] != init_err[i])eNum++;
	}

	int black_iter = 0;
	int gray_iter = 0;
	const int tau = 3;

	for (int j = 0; j < r; j++) { //deal with poly1
								  // i��j�� poly1   r+i-j
		int cnt = 0;
		/*for (int i = 0; i < r; i++) {
			char mat_ele = poly1[(r + i - j) % r];
			if (mat_ele == 1) {
				if (tmp_s[i] == 1)cnt++;
			}
		}*/
		int bg1 = 0;
		while (idx1[bg1] != -1) {
			// idx1[bg1]=(i-j)%r
			if (tmp_s[(j + idx1[bg1]) % r] == 1) { cnt++; if (dbg_level)cout << "dbg upc:\t" << (j + idx1[bg1]) % r << " bad" << endl; }
			bg1++;
		}

		if (cnt >= T) {
			y[j] = 1 - y[j];
			black[black_iter++] = j;
			if (dbg_level)cout << "dbg flip " << j << endl;
		}
		else if (cnt >= T - tau) {
			gray[gray_iter++] = j;
		}

		//dbg
		if (dbg_err_num) {
			if (cnt >= T) {
				if (y[j] == init_err[j])errFlipNum[eNum][tmp_iter]++;
				else corFlipNum[eNum][tmp_iter]++;
			}
			else {
				if (y[j] == init_err[j])corRemNum[eNum][tmp_iter]++;
				else errRemNum[eNum][tmp_iter]++;
			}
		}
	}

	for (int j = r; j < n; j++) { //deal with poly2
								  // i��j�� poly2   r+i-j
		int cnt = 0;

		int bg2 = 0;
		while (idx2[bg2] != -1) {
			// idx1[bg1]=(i-j)%r
			if (tmp_s[(j + idx2[bg2]) % r] == 1)cnt++;
			bg2++;
		}

		if (cnt >= T) {
			y[j] = 1 - y[j];
			black[black_iter++] = j;
			if (dbg_level)cout << "dbg flip " << j << endl;
		}
		else if (cnt >= T - tau) {
			gray[gray_iter++] = j;
		}

		//dbg
		if (dbg_err_num) {
			if (cnt >= T) {
				if (y[j] == init_err[j])errFlipNum[eNum][tmp_iter]++;
				else corFlipNum[eNum][tmp_iter]++;
			}
			else {
				if (y[j] == init_err[j])corRemNum[eNum][tmp_iter]++;
				else errRemNum[eNum][tmp_iter]++;
			}
		}
	}
	black[black_iter] = -1;
	gray[gray_iter] = -1;
	if (dbg_level) {
		cout << "dbg black:" << endl;
		for (int i = 0; i <= black_iter; i++) {
			cout << black[i] << " ";
		}cout << endl;
	}
}

void BFMaskedIterFast(char tmp_s[], char y[], int mask[], int idx1[], int idx2[], int T) {
	//dbg
	int eNum = 0;
	for (int i = 0; i < n; i++) {
		if (y[i] != init_err[i])eNum++;
	}

	int n = 2 * r;
	int mask_iter = 0;
	while (mask[mask_iter] != -1) {
		int refresh_idx = mask[mask_iter];
		int cnt = 0;
		if (refresh_idx < r) {
			// in poly1
			int bg1 = 0;
			while (idx1[bg1] != -1) {
				// idx1[bg1]=(i-j)%r
				if (tmp_s[(refresh_idx + idx1[bg1]) % r] == 1)cnt++;
				bg1++;
			}
			if (cnt >= T) {
				y[refresh_idx] = 1 - y[refresh_idx];
			}

		}
		else {
			int bg2 = 0;
			while (idx2[bg2] != -1) {
				// idx1[bg1]=(i-j)%r
				if (tmp_s[(refresh_idx + idx2[bg2]) % r] == 1)cnt++;
				bg2++;
			}
			if (cnt >= T) {
				y[refresh_idx] = 1 - y[refresh_idx];
			}
		}
		//dbg
		if (dbg_err_num) {
			if (cnt >= T) {
				if (y[refresh_idx] == init_err[refresh_idx])errFlipNum[eNum][tmp_iter]++;
				else corFlipNum[eNum][tmp_iter]++;
			}
			else {
				if (y[refresh_idx] == init_err[refresh_idx])corRemNum[eNum][tmp_iter]++;
				else errRemNum[eNum][tmp_iter]++;
			}
		}

		mask_iter++;
	}

	
}


void newIterFast(char tmp_s[], char y[], int idx1[],int idx2[], int T) {
	/*
		idx1[0] = first element a0  s.t. poly1[a0]=1
		idx1[1] -> poly1[idx[1]]=1
		...
		idx1[v-1] -> poly1[idx1[v-1]]=1
		idx1[v] = -1
	*/

	//dbg
	int eNum = 0;
	for (int i = 0; i < n; i++) {
		if (y[i] != init_err[i])eNum++;
	}

	int black_iter = 0;
	int gray_iter = 0;

	for (int j = 0; j < r; j++) { //deal with poly1
								  // i��j�� poly1   r+i-j
		int cnt = 0;

		int bg1 = 0;
		while (idx1[bg1] != -1) {
			// idx1[bg1]=(i-j)%r
			if (tmp_s[(j + idx1[bg1]) % r] == 1) { cnt++; if (dbg_level)cout << "dbg upc:\t" << (j + idx1[bg1]) % r << " bad" << endl; }
			bg1++;
		}

		if (cnt >= T) {
			y[j] = 1 - y[j];
			if (dbg_level)cout << "dbg flip " << j << endl;
		}

		//dbg
		
	}

	for (int j = r; j < n; j++) { //deal with poly2
								  // i��j�� poly2   r+i-j
		int cnt = 0;

		int bg2 = 0;
		while (idx2[bg2] != -1) {
			// idx1[bg1]=(i-j)%r
			if (tmp_s[(j + idx2[bg2]) % r] == 1)cnt++;
			bg2++;
		}

		if (cnt >= T) {
			y[j] = 1 - y[j];
			
		}
		

		//dbg
		if (dbg_err_num) {
			if (cnt >= T) {
				if (y[j] == init_err[j])errFlipNum[eNum][tmp_iter]++;
				else corFlipNum[eNum][tmp_iter]++;
			}
			else {
				if (y[j] == init_err[j])corRemNum[eNum][tmp_iter]++;
				else errRemNum[eNum][tmp_iter]++;
			}
		}
	}

}



int thresholdFast(char s[]) {
	//return v / 2;
	int sum = 0;
	for (int i = 0; i < r; i++) {
		sum += s[i];
	}
	//int res=int(0.009*sum + 11.5);
	int res = int(0.0069722*sum + 13.530);
	if (res < v / 2+1) res = v / 2+1;
	//int res = w / 2 + 3;
	return res;
}

int thresholdNew(char s[], char ss[], int i){
	int sum = 0;
	for (int i = 0; i < r; i++) {
		sum += s[i];
	}
	//int res=int(0.009*sum + 11.5);
	double Tp = double(0.006258*sum + 11.094);
	double M = (v+1)/2;
	int delta = 3;
	double T = 0;
	if(i==1){
		T = Tp + delta;
	}
	else if (i==2){
		T = (2*Tp+M)/3.0 + delta;
	}
	else if (i==3){
		T = (Tp+2*M)/3.0 + delta;
	}
	else{
		T = M + delta;
	}
	//if (res < v / 2+1) res = v / 2+1;
	//int res = w / 2 + 3;
	double res = T;
	sum = 0;
	for (int i = 0; i < r; i++) {
		sum += ss[i];
	}
	double fss = double(0.006258*sum+11.094);
	if (res<fss)res=fss;
	//cout<<"res="<<res<<endl;
	return int(res+0.9999999999);
}

int newDecoderFast(){
	char y[n];
	getRandVec(y, n, 0);
	int max_iter = 7;
	char tmp_s[r];
	for (int i = 0; i < r; i++)tmp_s[i] = init_synd[i];

	int idx1[r];
	int idx2[r];
	int i1 = 0, i2 = 0;
	for (int i = 0; i < r; i++) {
		if (poly1[i])idx1[i1++] = i;
		if (poly2[i])idx2[i2++] = i;
	}
	idx1[i1] = idx2[i2] = -1;
	if (dbg_level) {
		cout << "dbg:p1=" << endl;
		for (int i = 0; i < r; i++) {
			cout << (int)poly1[i] << " ";
		}cout << endl;

		cout << "dbg:i1=" << i1 << endl;
		for (int i = 0; i < i1; i++) {
			cout << idx1[i] << " ";
		}cout << endl;
	}

	int iter = 0;
	while (!checkEqual(tmp_s, all_zero, r)) {
		iter++;
		if (iter >= max_iter)break;

		//int T = thresholdFast(tmp_s);
		int T = thresholdNew(init_synd,tmp_s,iter);


		newIterFast(tmp_s,y,idx1,idx2,T);
		//BFIterFast(tmp_s, y, black_idx, gray_idx,idx1,idx2,T);
		//matrixMult(poly1, poly2, y, tmp_s, r);
		matrixMultFast(idx1, idx2, y, tmp_s, r);
		vectorAdd(tmp_s, init_synd, tmp_s, r);
		
	}

	if (checkEqual(tmp_s, all_zero, r)) {
		int sum = 0;
		for (int i = 0; i < n; i++)sum += y[i];
		//printVec(y, n);
		//cout << "decode succ with wt(e)=" << sum << endl;

		return 1;
	}
	else {
		cout << "decode fail new decoder" << endl;
		return 0;
	}
}


int blackGrayFlip2Fast() {
	// given H s, output e s.t. He=s
	
	char y[n];
	getRandVec(y, n, 0);
	int max_iter = 6;
	char tmp_s[r];
	for (int i = 0; i < r; i++)tmp_s[i] = init_synd[i];

	int idx1[r];
	int idx2[r];
	int i1 = 0, i2 = 0;
	for (int i = 0; i < r; i++) {
		if (poly1[i])idx1[i1++] = i;
		if (poly2[i])idx2[i2++] = i;
	}
	idx1[i1] = idx2[i2] = -1;
	if (dbg_level) {
		cout << "dbg:p1=" << endl;
		for (int i = 0; i < r; i++) {
			cout << (int)poly1[i] << " ";
		}cout << endl;

		cout << "dbg:i1=" << i1 << endl;
		for (int i = 0; i < i1; i++) {
			cout << idx1[i] << " ";
		}cout << endl;
	}

	int iter = 0;
	while (!checkEqual(tmp_s, all_zero, r)) {
		iter++;
		if (iter >= max_iter)break;

		int T = thresholdFast(tmp_s);
		
		int black_idx[n];
		int gray_idx[n];

		if (dbg_level)cout << "dbg Threshold:" << T << endl;
		BFIterFast(tmp_s, y, black_idx, gray_idx,idx1,idx2,T);
		//matrixMult(poly1, poly2, y, tmp_s, r);
		matrixMultFast(idx1, idx2, y, tmp_s, r);
		vectorAdd(tmp_s, init_synd, tmp_s, r);
		if (iter == 1) {
			BFMaskedIterFast(tmp_s, y, black_idx,idx1,idx2, (v + 1) / 2 + 1);
			//matrixMult(poly1, poly2, y, tmp_s, r);
			matrixMultFast(idx1, idx2, y, tmp_s, r);
			vectorAdd(tmp_s, init_synd, tmp_s, r);
			BFMaskedIterFast(tmp_s, y, black_idx, idx1, idx2, (v + 1) / 2 + 1);
			//matrixMult(poly1, poly2, y, tmp_s, r);
			matrixMultFast(idx1, idx2, y, tmp_s, r);
			vectorAdd(tmp_s, init_synd, tmp_s, r);
		}
	}

	if (checkEqual(tmp_s, all_zero, r)) {
		int sum = 0;
		for (int i = 0; i < n; i++)sum += y[i];
		//printVec(y, n);
		//cout << "decode succ with wt(e)=" << sum << endl;

		return 1;
	}
	else {
		cout << "decode fail black-black" << endl;
		return 0;
	}

	
}

int blackGrayFlipFast() {
	// given H s, output e s.t. He=s

	char y[n];
	getRandVec(y, n, 0);
	int max_iter = 6;
	char tmp_s[r];
	for (int i = 0; i < r; i++)tmp_s[i] = init_synd[i];

	int idx1[r];
	int idx2[r];
	int i1 = 0, i2 = 0;
	for (int i = 0; i < r; i++) {
		if (poly1[i])idx1[i1++] = i;
		if (poly2[i])idx2[i2++] = i;
	}
	idx1[i1] = idx2[i2] = -1;
	if (dbg_level) {
		cout << "dbg:p1=" << endl;
		for (int i = 0; i < r; i++) {
			cout << (int)poly1[i] << " ";
		}cout << endl;

		cout << "dbg:i1=" << i1 << endl;
		for (int i = 0; i < i1; i++) {
			cout << idx1[i] << " ";
		}cout << endl;
	}

	// get Two Num
	int two_num = getTwoNum(idx1,idx2,init_err);
	int one_num = getOneNum(idx1, idx2, init_err);

	int iter = 0;
	tmp_iter = 0;

	// check err num
	int err_num_path[100];
	int path_iter = 0;

	int wei_num_path[100];
	int wei_iter = 0;


	while (!checkEqual(tmp_s, all_zero, r)) {
		iter++;
		if (iter >= max_iter)break;

		int T = thresholdFast(tmp_s);
		//cout << "dbg get threshold=" << T << endl;

		int black_idx[n];
		int gray_idx[n];
		//dbg 
		//checkErr(y);
		err_num_path[path_iter++] = getErrNum(y);
		wei_num_path[wei_iter++] = getWeiNum(y);

		if (dbg_level)cout << "dbg Threshold:" << T << endl;
		BFIterFast(tmp_s, y, black_idx, gray_idx, idx1, idx2, T);


		//matrixMult(poly1, poly2, y, tmp_s, r);
		matrixMultFast(idx1, idx2, y, tmp_s, r);
		vectorAdd(tmp_s, init_synd, tmp_s, r);
		tmp_iter++;
		if (iter == 1) {
			//dbg 
			//checkErr(y);
			err_num_path[path_iter++] = getErrNum(y);
			wei_num_path[wei_iter++] = getWeiNum(y);

			BFMaskedIterFast(tmp_s, y, black_idx, idx1, idx2, (v + 1) / 2 + 1);
			//matrixMult(poly1, poly2, y, tmp_s, r);
			matrixMultFast(idx1, idx2, y, tmp_s, r);
			vectorAdd(tmp_s, init_synd, tmp_s, r);
			tmp_iter++;
			//dbg 
			//checkErr(y);
			err_num_path[path_iter++] = getErrNum(y);
			wei_num_path[wei_iter++] = getWeiNum(y);

			BFMaskedIterFast(tmp_s, y, gray_idx, idx1, idx2, (v + 1) / 2 + 1);
			//matrixMult(poly1, poly2, y, tmp_s, r);
			matrixMultFast(idx1, idx2, y, tmp_s, r);
			vectorAdd(tmp_s, init_synd, tmp_s, r);
			tmp_iter++;
		}
	}

	if (checkEqual(tmp_s, all_zero, r)) {
		int sum = 0;
		for (int i = 0; i < n; i++)sum += y[i];
		//printVec(y, n);
		//cout << "decode succ with wt(e)=" << sum << endl;
		two_num_succ[two_num]++;
		one_num_succ[one_num]++;
		return 1;
	}
	else {
		cout << "decode fail black-gray" << endl;
		two_num_fail[two_num]++;
		one_num_fail[one_num]++;
		return 0;
		// output to file
		ofstream ofs;
		ofs.open("data/output_err_4k5_00out_example.txt",ios::app);
		ofs << "------decode fail" << endl;
		int idx1[r];
		int idx2[r];
		int i1 = 0, i2 = 0;
		for (int i = 0; i < r; i++) {
			if (poly1[i])idx1[i1++] = i;
			if (poly2[i])idx2[i2++] = i;
		}
		idx1[i1] = idx2[i2] = -1;
		int erridx[n];
		int ee = 0;
		for (int i = 0; i < n; i++) {
			if (init_err[i])erridx[ee++] = i;
		}
		erridx[ee] = -1;
		ofs << "err num" << endl;
		for (int i = 0; i < 7; i++) {
			ofs << err_num_path[i]<<'\t';
		}ofs << endl;

		ofs << "wei num" << endl;
		for (int i = 0; i < 7; i++) {
			ofs <<wei_num_path[i] << '\t';
		}ofs << endl;

		ofs << "idx1:" << endl;
		int iter = 0;
		while (idx1[iter] != -1) {
			ofs << idx1[iter++] << '\t';
		}
		ofs << endl<<"idx2:" << endl;
		iter = 0;
		while (idx2[iter] != -1) {
			ofs << idx2[iter++] << '\t';
		}
		ofs << endl<<"err:" << endl;
		iter = 0;
		while (erridx[iter] != -1) {
			ofs << erridx[iter++] << '\t';
		}ofs << endl << "................" << endl;



		ofs << "poly1:" << endl;
		for (int i = 0; i < r; i++) {
			ofs << (int)(poly1[i]);
			if (i % 500 == 0)ofs << endl;
		}
		ofs << endl;
		ofs << "poly2:" << endl;
		for (int i = 0; i < r; i++) {
			ofs << (int)(poly2[i]);
			if (i % 500 == 0)ofs << endl;
		}
		ofs << endl;
		ofs << "error:" << endl;
		for (int i = 0; i < n; i++) {
			ofs << (int)(init_err[i]) ;
			if (i % 500 == 0)ofs << endl;
		}ofs << endl;

		



		return 0;
	}


}

// our decoder

int col_p1_offset = 0;
int col_p2_offset = 0;

int getColumnInteract(){
	// our new decoder
	int short_poly1_interact[n];
	int short_poly2_interact[n];

	int col_poly1_max = 0;
	int col_poly2_max = 0;

	// init with all 0
	for(int i=0;i<n;i++){
		short_poly1_interact[i] = short_poly2_interact[i] = 0;
	}

	int idx1[r];
	int idx2[r];
	int i1 = 0, i2 = 0;
	for (int i = 0; i < r; i++) {
		if (poly1[i])idx1[i1++] = i;
		if (poly2[i])idx2[i2++] = i;
	}
	idx1[i1] = idx2[i2] = -1;

	// column i
	
    // poly1 interact poly1
    for(int j=0;j<v;j++){
        // row idx[j]+i = 1
        int tmpRow = (idx1[j]+0+r)%r;
        for(int l=0;l<v;l++){
            int tmpCol = (tmpRow-idx1[l]+r)%r;
            short_poly1_interact[tmpCol]++;
        }
    }
    // poly1 interact poly2
    for(int j=0;j<v;j++){
        // row idx[j]+i = 1
        int tmpRow = (idx1[j]+0+r)%r;
        for(int l=0;l<v;l++){
            int tmpCol = (tmpRow-idx2[l]+r)%r + r;
            short_poly1_interact[tmpCol]++;
        }
    }
	

	
    // poly2 interact poly1
    for(int j=0;j<v;j++){
        // row idx[j]+i = 1
        int tmpRow = (idx2[j]+0+r)%r;
        for(int l=0;l<v;l++){
            int tmpCol = (tmpRow-idx1[l]+r)%r;
            short_poly2_interact[tmpCol]++;
        }
    }
    // poly1 interact poly2
    for(int j=0;j<v;j++){
        // row idx[j]+i = 1
        int tmpRow = (idx2[j]+0+r)%r;
        for(int l=0;l<v;l++){
            int tmpCol = (tmpRow-idx2[l]+r)%r + r;
            short_poly2_interact[tmpCol]++;
        }
    }
	

    int tmp_p1_max = 0;
    for(int i=1;i<r;i++){
        if(short_poly1_interact[i]>tmp_p1_max){
            tmp_p1_max = short_poly1_interact[i];
            col_poly1_max = i;
        }
    }

    int tmp_p2_max = 0;
    for(int i=r+1;i<n;i++){
        if(short_poly2_interact[i]>tmp_p2_max){
            tmp_p2_max = short_poly2_interact[i];
            col_poly2_max = i;
        }
    }
    // cout<<"poly1 interact:"<<endl;
    // for(int i=0;i<n;i++)cout<<short_poly1_interact[i]<<" ";
    // cout<<endl;

    // cout<<"poly2 interact:"<<endl;
    // for(int i=0;i<n;i++)cout<<short_poly2_interact[i]<<" ";
    // cout<<endl;


    //cout<<"col_p1_max="<<col_poly1_max<<" tmp_p1_max="<<tmp_p1_max   <<endl;
	//cout<<"col_p2_max="<<col_poly2_max<<" tmp_p2_max="<<tmp_p2_max <<  endl;

	col_p1_offset = col_poly1_max;
	col_p2_offset = col_poly2_max;
    return 0;
}

int thresholdOur(char s[], char ss[], int i){
	int sum = 0;
	for (int i = 0; i < r; i++) {
		sum += s[i];
	}
	//int res=int(0.009*sum + 11.5);
	double Tp = double(0.006258*sum + 11.094);
	double M = (v+1)/2;
	int delta = 3;
	double T = 0;
	if(i<=6){
		T = Tp + delta;
	}
	else if (i<=7){
		T = (2*Tp+M)/3.0 + delta;
	}
	else if (i<=8){
		T = (Tp+2*M)/3.0 + delta;
	}
	else{
		T = M + delta;
	}
	//if (res < v / 2+1) res = v / 2+1;
	//int res = w / 2 + 3;
	double res = T;
	sum = 0;
	for (int i = 0; i < r; i++) {
		sum += ss[i];
	}
	double fss = double(0.006258*sum+11.094);
	if (res<fss)res=fss;
	//cout<<"res="<<res<<endl;
	return int(res+0.9999999999);
}

int normal_upc[r];
int err_upc[r];

void ourIterFast(char tmp_s[], char y[], int idx1[],int idx2[], int T, int iter) {
	/*
		idx1[0] = first element a0  s.t. poly1[a0]=1
		idx1[1] -> poly1[idx[1]]=1
		...
		idx1[v-1] -> poly1[idx1[v-1]]=1
		idx1[v] = -1
	*/

	//dbg
	int eNum = 0;
	for (int i = 0; i < n; i++) {
		if (y[i] != init_err[i])eNum++;
	}

	int black_iter = 0;
	int gray_iter = 0;

	int tot_cnt = 0;
	int err_cnt = 0;

	for (int j = 0; j < r; j++) { //deal with poly1
								  // i��j�� poly1   r+i-j
		int cnt = 0;

		int same_row = 0;
		int diff_row = 0;

		int bg1 = 0;

		

		while (idx1[bg1] != -1) {
			// idx1[bg1]=(i-j)%r
			//if (tmp_s[(j + idx1[bg1]) % r] == 1) { cnt++; if (dbg_level)cout << "dbg upc:\t" << (j + idx1[bg1]) % r << " bad" << endl; }
			
			// TODO change to our decoder
			// same or different row ?
			if(false && iter<=3){
				int tmp_row = (j + idx1[bg1]) % r;
				int tmp_col_plus = (j+col_p1_offset) % r;
				int tmp_col_minus = (r+j-col_p1_offset) % r;
				

				if(poly1[(r+tmp_row-tmp_col_plus)%r]==1){
					same_row++;
				}
				else if(poly1[(r+tmp_row-tmp_col_minus)%r]==1){
					same_row++;
				}
				else{
					diff_row ++;
					if (tmp_s[(j + idx1[bg1]) % r] == 1)cnt++;
				}
				
			}
			else{
				if (tmp_s[(j + idx1[bg1]) % r] == 1) { cnt++; if (dbg_level)cout << "dbg upc:\t" << (j + idx1[bg1]) % r << " bad" << endl; }
			}
			bg1++;
		}

		if(iter>=4888888888){
			// TODO cnt with same or diff row -> origin cnt
			//cout<<"same row="<<same_row<<" diff row="<<diff_row<<" cnt="<<cnt<<endl;
			cnt = (int)( (cnt+0.0)*(same_row+diff_row+0.0)/(diff_row+0.0) );
			//cout<<"after cnt="<<cnt<<endl;
		}
		else{
			//pass
		}

		if (cnt >= T) {
			y[j] = 1 - y[j];
			if (dbg_level)cout << "dbg flip " << j << endl;
		}

		//dbg
		if(init_err[j]==1){
			err_cnt+=cnt;
			err_upc[cnt]++;
		}
		tot_cnt+=cnt;
		normal_upc[cnt]++;


	}

	
	for (int j = r; j < n; j++) { //deal with poly2
								  // i��j�� poly2   r+i-j
		int cnt = 0;

		int bg2 = 0;
		while (idx2[bg2] != -1) {
			// idx1[bg1]=(i-j)%r
			if (tmp_s[(j + idx2[bg2]) % r] == 1)cnt++;
			bg2++;
		}

		if (cnt >= T) {
			y[j] = 1 - y[j];
			
		}


		

		//dbg
		if (dbg_err_num) {
			if (cnt >= T) {
				if (y[j] == init_err[j])errFlipNum[eNum][tmp_iter]++;
				else corFlipNum[eNum][tmp_iter]++;
			}
			else {
				if (y[j] == init_err[j])corRemNum[eNum][tmp_iter]++;
				else errRemNum[eNum][tmp_iter]++;
			}
		}

		if(init_err[j]==1){
			err_cnt+=cnt;
			err_upc[cnt]++;
		}
		tot_cnt+=cnt;
		normal_upc[cnt]++;
	}

	if(print_upc && iter==1){
		cout<<"dbg avg_tot_cnt="<<(tot_cnt+0.0)/n<<" avg_err_cnt="<<(err_cnt+0.0)/t<<endl;
		int sum = 0;
		for(int i=0;i<v;i++){
			sum += normal_upc[i];
			cout<<i<<":"<<normal_upc[i]<<'\t'<<err_upc[i]<<'\t'<<n-sum<<endl;
		}cout<<endl;
	}


}

int ourDecoderFast(){
	//init
	getColumnInteract();

	char y[n];
	getRandVec(y, n, 0);
	int max_iter = 12;
	char tmp_s[r];
	for (int i = 0; i < r; i++)tmp_s[i] = init_synd[i];

	int idx1[r];
	int idx2[r];
	int i1 = 0, i2 = 0;
	for (int i = 0; i < r; i++) {
		if (poly1[i])idx1[i1++] = i;
		if (poly2[i])idx2[i2++] = i;
	}
	idx1[i1] = idx2[i2] = -1;


	int iter = 0;
	while (!checkEqual(tmp_s, all_zero, r)) {
		iter++;
		if (iter >= max_iter)break;

		

		//int T = thresholdFast(tmp_s);
		int T = thresholdOur(init_synd,tmp_s,iter);


		ourIterFast(tmp_s,y,idx1,idx2,T,iter);
		matrixMultFast(idx1, idx2, y, tmp_s, r);
		vectorAdd(tmp_s, init_synd, tmp_s, r);

		// check weight of tmps
		// int sum = 0;
		// cout<<"iter="<<iter<<" maxiter="<<max_iter<<endl;
		// for(int i=0;i<r;i++)sum+=tmp_s[i];
		// cout<<"!!! weight s="<<sum<<endl;
		// int correct = 0;
		// int wrong = 0;
		// for(int i=0;i<n;i++){
		// 	if(y[i]==1&&init_err[i]==1)correct++;
		// 	if(y[i]==1&&init_err[i]==0)wrong++;
		// }
		// cout<<"??? weight correct="<<correct<<" wrong="<<wrong<<endl;
		// cout<<"----------------"<<endl;
		
	}

	if (checkEqual(tmp_s, all_zero, r)) {
		int sum = 0;
		for (int i = 0; i < n; i++)sum += y[i];

		// sum = 0;
		// for(int i=0;i<r;i++)sum+=tmp_s[i];
		// cout<<"!!! weight s="<<sum<<endl;
		// sum = 0;
		// for(int i=0;i<n;i++){
		// 	if(init_err[i]!=y[i])sum++;
		// }
		// cout<<"??? weight err="<<sum<<endl;

		return 1;
	}
	else {
		cout << "decode fail new decoder" << endl;
		// // check weight of tmps
		// int sum = 0;
		// for(int i=0;i<r;i++)sum+=tmp_s[i];
		// cout<<"!!! weight s="<<sum<<endl;
		// sum = 0;
		// for(int i=0;i<n;i++){
		// 	if(y[i])sum++;
		// }
		// cout<<"??? weight err="<<sum<<endl;
		return 0;
	}
}


//

int dbg_iter = false;

void tripleIterFast(char tmp_s[], char y[], int idx1[],int idx2[], int idx3[], int T, int iter) {
	/*
		idx1[0] = first element a0  s.t. poly1[a0]=1
		idx1[1] -> poly1[idx[1]]=1
		...
		idx1[v-1] -> poly1[idx1[v-1]]=1
		idx1[v] = -1
	*/

	//dbg
	int eNum = 0;
	int y1_e1 = 0;
	int y1_e0 = 0;
	int y0_e0 = 0;
	int y0_e1 = 0;
	for (int i = 0; i < n; i++) {
		if (y[i] != init_err[i])eNum++;
		if(y[i]==1 && init_err[i]==1)y1_e1++;
		if(y[i]==1 && init_err[i]==0)y1_e0++;
		if(y[i]==0 && init_err[i]==1)y0_e1++;
		
	}
	if(dbg_iter){
		cout<<"iter="<<iter<<endl;
		cout<<"enum="<<eNum<<endl;
		cout<<"y1e1="<<y1_e1<<endl;
		cout<<"y1e0="<<y1_e0<<endl;
		cout<<"y0e1="<<y0_e1<<endl;
		cout<<"T="<<T<<endl;
		cout<<"........."<<endl;
	}

	int black_iter = 0;
	int gray_iter = 0;

	int tot_cnt = 0;
	int err_cnt = 0;

	for (int j = 0; j < r; j++) { //deal with poly1
								  // i��j�� poly1   r+i-j
		int cnt = 0;

		int same_row = 0;
		int diff_row = 0;

		int bg1 = 0;

		while (idx1[bg1] != -1) {
			if (tmp_s[(j + idx1[bg1]) % r] == 1) { cnt++; if (dbg_level)cout << "dbg upc:\t" << (j + idx1[bg1]) % r << " bad" << endl; }
			bg1++;
		}

		if(dbg_iter)if(init_err[j]==1&&y[j]==0 || init_err[j]==0&&y[j]==1)cout<<"dbg j="<<j<<" cnt="<<cnt<<" y[j]="<<(int)(y[j])<<endl;
		if (cnt >= T) {
			y[j] = 1 - y[j];
			if (dbg_level)cout << "dbg flip " << j << endl;
		}
		//dbg
		if(init_err[j]==1){
			err_cnt+=cnt;
			err_upc[cnt]++;
		}
		tot_cnt+=cnt;
		normal_upc[cnt]++;
	}

	
	for (int j = r; j < 2*r; j++) { //deal with poly2
								  // i��j�� poly2   r+i-j
		int cnt = 0;

		int bg2 = 0;
		while (idx2[bg2] != -1) {
			if (tmp_s[(j + idx2[bg2]) % r] == 1)cnt++;
			bg2++;
		}
		if(dbg_iter)if(init_err[j]==1&&y[j]==0 || init_err[j]==0&&y[j]==1)cout<<"dbg j="<<j<<" cnt="<<cnt<<" y[j]="<<(int)(y[j])<<endl;
		if (cnt >= T) {
			y[j] = 1 - y[j];
			
		}

	}

	for (int j = 2*r; j < n; j++) { //deal with poly3
		int cnt = 0;
		int bg3 = 0;
		while (idx3[bg3] != -1) {
			if (tmp_s[(j + idx3[bg3]) % r] == 1)cnt++;
			bg3++;
		}
		if(dbg_iter)if(init_err[j]==1&&y[j]==0 || init_err[j]==0&&y[j]==1)cout<<"dbg j="<<j<<" cnt="<<cnt<<" y[j]="<<(int)(y[j])<<endl;
		if (cnt >= T) {
			y[j] = 1 - y[j];		
		}
	}


}



int thresholdTriple_our(char y[], char s[], char ss[], int i){
	double co_a,co_b;
	co_a = -0.02;
	co_b = 19-1;

	int sum = 0;
	for (int i = 0; i < r; i++) {
		sum += s[i];
	}

	int sum_y = 0;
	for(int i=0;i<r;i++){
		sum_y += y[i];
	}

	double Tp; // = double(0.003*sum + 11.094);
	double M = (v+1)/2;
	Tp = M+3;
	//Tp = double(co_a*sum+co_b);

	if(sum_y >= t){ // too many error
		M += 3;
	}
	else{
		Tp =  co_a*sum_y + co_b;
	}

	int delta = 3;
	double T = 0;
	if(i<=1){
		T = Tp + delta;
	}
	else if (i<=2){
		T = (2*Tp+M)/3.0 + delta;
	}
	else if (i<=3){
		T = (Tp+2*M)/3.0 + delta;
	}
	else if (i<=4){
		T = M + delta;
	}
	else if(i<=5){
		T = M + delta - 1;
	}
	else{
		T = M + delta - 2;
	}

	//if (res < v / 2+1) res = v / 2+1;
	//int res = w / 2 + 3;
	

	double res = T;
	// double fss = double(co_a*sum+co_b);
	// if (res<fss)res=fss;
	return int(res+0.9999999999);
}

int thresholdTriple(char y[],char s[],char ss[],int i){
	// s:init_synd   ss:updated_synd
	double co_a,co_b;
	co_a = 0.0031539347272762086;
	co_b = 8.604031956348965;

	int sum = 0;
	for (int i = 0; i < r; i++) {
		sum += s[i];
	}



	double Tp  = double(co_a*sum + co_b);
	//cout<<"i="<<i<< " sum="<<sum<<" Tp="<<Tp<<endl;
	double M = (v+1)/2;
	//Tp = M+3;


	int delta = 3;
	double T = 0;
	if(i<=1){
		T = Tp + delta;
	}
	else if (i<=2){
		T = (2*Tp+M)/3.0 + delta;
	}
	else if (i<=3){
		T = (Tp+2*M)/3.0 + delta;
	}
	else if (i<=4){
		T = M + delta;
	}


	//if (res < v / 2+1) res = v / 2+1;
	//int res = w / 2 + 3;
	
	sum = 0;
	for (int i = 0; i < r; i++) {
		sum += ss[i];
	}

	double res = T;
	double fss = double(co_a*sum+co_b);
	if (res<fss)res=fss;
	//cout<<"final T="<<int(res+0.9999999999) <<endl;
	return int(res+0.9999999999);

}

int tripleDecoderFast(){
	char y[n];
	getRandVec(y, n, 0);
	//int max_iter = 7;
	char tmp_s[r];
	for (int i = 0; i < r; i++)tmp_s[i] = init_synd[i];

	int idx1[r];
	int idx2[r];
	int idx3[r];
	int i1 = 0, i2 = 0, i3 = 0;
	for (int i = 0; i < r; i++) {
		if (poly1[i])idx1[i1++] = i;
		if (poly2[i])idx2[i2++] = i;
		if (poly3[i])idx3[i3++] = i;
	}
	idx1[i1] = idx2[i2] = idx3[i3] = -1;
	if (false) {
		cout << "dbg:p1=" << endl;
		for (int i = 0; i < r; i++) {
			cout << (int)poly1[i] << " ";
		}cout << endl;

		cout << "dbg:i1=" << i1 << endl;
		for (int i = 0; i < i1; i++) {
			cout << idx1[i] << " ";
		}cout << endl;
	}

	int iter = 0;
	while (!checkEqual(tmp_s, all_zero, r)) {
		iter++;
		if (iter >= max_iter)break;

		int T = thresholdTriple(y,init_synd,tmp_s,iter);
		//cout<<"iter="<<iter<<" T="<<T<<endl;


		tripleIterFast(tmp_s,y,idx1,idx2,idx3,T,iter);


		//matrixMultFast(idx1, idx2, y, tmp_s, r);
		tripleMatrixMultFast(idx1,idx2,idx3,y,tmp_s,r);
		vectorAdd(tmp_s, init_synd, tmp_s, r);
		
	}

	if (checkEqual(tmp_s, all_zero, r)) {
		int sum = 0;
		for (int i = 0; i < n; i++)sum += y[i];


		return 1;
	}
	else {
		int p1_ok = 1;
		int p2_ok = 1;
		int p3_ok = 1;
		for(int i=0;i<r;i++){
			if(y[i]!=init_err[i])p1_ok=0;
		}
		for(int i=r;i<2*r;i++){
			if(y[i]!=init_err[i])p2_ok=0;
		}
		for(int i=2*r;i<3*r;i++){
			if(y[i]!=init_err[i])p3_ok=0;
		}
		if(p1_ok+p2_ok+p3_ok>=1) return 1;

		cout << "decode fail triple decoder" << endl;
		//return 0;

		dbg_iter = false;
		{
			char y[n];
			getRandVec(y, n, 0);
			//int max_iter = 7;
			char tmp_s[r];
			for (int i = 0; i < r; i++)tmp_s[i] = init_synd[i];

			int idx1[r];
			int idx2[r];
			int idx3[r];
			int i1 = 0, i2 = 0, i3 = 0;
			for (int i = 0; i < r; i++) {
				if (poly1[i])idx1[i1++] = i;
				if (poly2[i])idx2[i2++] = i;
				if (poly3[i])idx3[i3++] = i;
			}
			idx1[i1] = idx2[i2] = idx3[i3] = -1;

			int iter = 0;
			while (!checkEqual(tmp_s, all_zero, r)) {
				iter++;
				if (iter >= max_iter)break;

				int T = thresholdTriple(y,init_synd,tmp_s,iter);
				//cout<<"iter="<<iter<<" T="<<T<<endl;


				tripleIterFast(tmp_s,y,idx1,idx2,idx3,T,iter);


				//matrixMultFast(idx1, idx2, y, tmp_s, r);
				tripleMatrixMultFast(idx1,idx2,idx3,y,tmp_s,r);
				vectorAdd(tmp_s, init_synd, tmp_s, r);
				
			}
		}

		dbg_iter = false;
		return 0;
	}
}