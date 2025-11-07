#include <iostream>
#include <cstdlib>
#include <math.h>
#include <time.h>
#include <assert.h>
#include "intersections.h"


#include "upcStatistical.h"
#include "util.h"
#include "fastbbf.h"
#include <omp.h>

#include <algorithm>

using namespace std;

int small_r = 1200;
int out_of = 3;
int only_key = 1;	// set only_key=1 iff key is special and error is rand
int tot_rand = 0;	// set tot_rand=1 iff key is rand and error is special (the DFR is almost average DFR)
int rand_err = 1;	// set rand_err=1 iff err is rand

int weak_err = 0;

int all_rand = 0;

int swap_unbalance = 0;
int swap_num_key = 2;
int swap_num_err = 5;

int split_poly1 = 0;
int split_offset = 100;

int poly2_weak = 0;
int small_r2 = 2100;

int unbalance_error = 0;
int left_error_num = 67+10;

int refresh_all_rand = 0;

int special_construct = 1;

int both_vector = 0;
int gather1_area = 1500;
int gather2_area = 1500;
int gather2_num = 20;

 
char poly1[r];
char poly2[r];
char poly3[r];
char poly[n];
char init_err[n];
char init_synd[r];
//#pragma omp threadprivate(poly1,poly2,init_synd,init_err)

char all_zero[r];
const int tau = 3; // T T-tau for threshold

long long errFlipNum[r][max_iter + 2];
long long corFlipNum[r][max_iter + 2];
long long errRemNum[r][max_iter + 2];
long long corRemNum[r][max_iter + 2];

int err_weight[n];

int two_num_succ[n];		//   ¼synd=2       
int two_num_fail[n];

int one_num_succ[n];		//   ¼synd=1       
int one_num_fail[n];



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

int initColumnInteract(){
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
    cout<<"poly1 interact:"<<endl;
    for(int i=0;i<n;i++)cout<<short_poly1_interact[i]<<" ";
    cout<<endl;

    cout<<"poly2 interact:"<<endl;
    for(int i=0;i<n;i++)cout<<short_poly2_interact[i]<<" ";
    cout<<endl;


    cout<<"col_p1_max="<<col_poly1_max<<" tmp_p1_max="<<tmp_p1_max   <<endl;
	cout<<"col_p2_max="<<col_poly2_max<<" tmp_p2_max="<<tmp_p2_max <<  endl;
    return col_poly1_max;
}


void printParameters() {
	printf("n=%d r=%d w=%d t=%d\n", n, r, w, t);
}

void initAll() {
	printParameters();
	
	//for (int i = 0; i < 10; i++)poly1[i] = 1;
	//getRandVec(poly1+10, r-10, v-10);
	getRandVec(poly1, r, v);
	getRandVec(poly2, r, v);
	getRandVec(init_err, n, t);
	getRandVec(init_synd, r, 0);

	getRandVec(all_zero, r, 0);

	matrixMult(poly1, poly2, init_err, init_synd, r);

	//dbg
	//printVec(poly1, r);
	//printVec(poly2, r);
}




int test_bbfast_weak_key() {
	// TODO
	//char init_err[n];
	getRandVec(init_err, n, 0);

	

	
	getRandVec(init_synd, r, 0);

	// rand again
	getRandVec(poly1, r, 0);
	getRandVec(poly2, r, 0);
	//poly1[0] = 1;
	
	// gather poly1
	poly1[0] = 1;
	getRandVec(&poly1[1], small_r-1, v-out_of-1);
	int last_idx=0;
	for(int i=0;i<small_r;i++){
		if(poly1[i]){last_idx=i;};
	}
	if(small_r<r)getRandVec(&poly1[last_idx+1], r - last_idx - 1,out_of);
	
	
	
	getRandVec(poly2, r, v);
	if(all_rand){
		getRandVec(poly1,r,v);
	}

    // split poly1
	// 把h0的聚集性质分开，聚集smallr/2位，全零split_offset位，聚集smallr/2位
    if(split_poly1){ 
        getRandVec(poly1,r,0);
        poly1[0] = 1;
        getRandVec(&poly1[1],small_r/2,v/2);
        getRandVec(&poly1[small_r+split_offset],small_r/2,v/2);
    }


    // poly2 weak
    if(poly2_weak){
        getRandVec(poly2,r,0);
        poly2[0] = 1;
        getRandVec(&poly2[1], small_r2-1, v-out_of-1);
        int last_idx=0;
        for(int i=0;i<small_r2;i++){
            if(poly2[i]){last_idx=i;};
        }
        if(small_r<r)getRandVec(&poly2[last_idx+1], r - last_idx - 1,out_of);
    }

	// dbg input

	
	
	
	
	
	if (only_key) {
		getRandVec(init_err, n, t);
	}
	if(weak_err){
		init_err[0] = 1;
		getRandVec(&init_err[1], small_r - 1, t/2 - out_of - 1);
		int last_idx=0;
		for(int i=0;i<small_r;i++){
			if(init_err[i]){last_idx=i;};
		}
		getRandVec(&init_err[last_idx+1], r - last_idx - 1, out_of);
		getRandVec(&init_err[r], r, t / 2);
	}

	if(tot_rand){
		// init_err[0] = 1;
		// getRandVec(&init_err[1], small_r - 1, t/2 - out_of - 1);
		// int last_idx=0;
		// for(int i=0;i<small_r;i++){
		// 	if(poly1[i]){last_idx=i;};
		// }
		// getRandVec(&init_err[last_idx+1], r - last_idx-1, out_of);
		// getRandVec(&init_err[r], r, t / 2);
	}
	if(rand_err){
		getRandVec(init_err,n,t);
	}
	if(unbalance_error){
		// 令左边有left_error_num个错误，这样聚集性质的密钥撞上错误数多的错误向量有更高DFR
		getRandVec(init_err,r,left_error_num);
		getRandVec(&init_err[r], r, t-left_error_num);
	}

	if(swap_unbalance){
		getRandVec(poly1,r,v-swap_num_key);
		getRandVec(poly2,r,v+swap_num_key);
		getRandVec(init_err, r, t / 2+swap_num_err);
		getRandVec(&init_err[r], r, t / 2-swap_num_err);
	}

	if(special_construct){
		// poly1 random
		// error make a false positive upc=71
		getRandVec(poly1,r,v);
		getRandVec(poly2,r,v);

		int idx1[r];
		int idx2[r];
		int i1 = 0, i2 = 0;
		for (int i = 0; i < r; i++) {
			if (poly1[i])idx1[i1++] = i;
			if (poly2[i])idx2[i2++] = i;
		}
		idx1[i1] = idx2[i2] = -1;

		int p1_first=idx1[v-1];
		int p1_second=idx1[v-2];

		// construct special error
		getRandVec(init_err,n,0);
		init_err[r-p1_first] = 1;
		init_err[r-p1_second] = 1;

		int tmpRow = 0;
		for(int i=0;i<r;i++){
			tmpRow = i;
			if(poly1[(tmpRow+p1_first)%r]==0){
				continue;
			}
			else{
				//cout<<"tmpRow="<<tmpRow<<endl;
			}

			// check if tmpRow and init_err has two intersect already
			int tmpSum = 0;
			for(int j=0;j<r;j++){
				if(init_err[j] && poly1[(tmpRow-j+r)%r] )
					tmpSum++;
			}
			for(int j=r;j<n;j++){
				if(init_err[j] && poly2[(tmpRow-j+n)%r] )
					tmpSum++;
			}
			//cout<<"tmpSum="<<tmpSum<<endl;
			if(tmpSum%2==0)continue;
			else{
				for(int j=0;j<r;j++){
					if(!init_err[j] && poly1[(tmpRow-j+r)%r] ){
						bool flag = true;
						for(int jj=0;jj<tmpRow;jj++){
							if(poly1[(r+jj+p1_first)%r]==1 && poly1[(r+jj-j)%r]==1 ){
								flag=false;
								break;
							}
						}
						if(!flag)continue;
						init_err[j] = 1;
						break;
					}
				}
			}
		}

		

		int tmp_err_sum = 0;
		for(int i=0;i<n;i++)tmp_err_sum+= init_err[i];
		//cout<<"tmp_err_sum="<<tmp_err_sum<<endl;

		long long maxi = 1<<30;
		maxi *= 2;
		maxi -= maxi%n;
		int imaxi = maxi;
		//cout<<"len="<<len<<" imaxi="<<imaxi<<endl;


		int sum = 0;
		int weight = t-tmp_err_sum;
		while (sum < weight) {
			int rd = rand()%r;
			if(rd>imaxi)continue;
			bool flag = true;
			for(int j=0;j<r;j++){
				if(poly1[(r+j+p1_first)%r]==1 && poly1[(r+j-rd)%r]==1 ){
					flag=false;
					break;
				}
			}
			if(!flag)continue;

			if (init_err[rd] == 0 ) {
				init_err[rd] = 1;
				sum++;
			}
		}

		//dbg print
		// cout<<"err:"<<endl;
		// printVec(init_err,n);
		// cout<<"mat:"<<endl;
		// for(int i=0;i<r;i++){
		// 	for(int j=0;j<r;j++){
		// 		cout<<(int)poly1[(i-j+r)%r]<<' ';
		// 	}
		// 	for(int j=0;j<r;j++){
		// 		cout<<(int)poly2[(i-j+r)%r]<<' ';
		// 	}cout<<endl;
		// }

	}

	if(both_vector){

		getRandVec(init_err, n, t);

		// gather poly1
		poly1[0] = 1;
		getRandVec(&poly1[1], gather1_area-1, v-out_of-1);
		int last_idx=0;
		for(int i=0;i<gather1_area;i++){
			if(poly1[i]){last_idx=i;};
		}
		if(gather1_area<r)getRandVec(&poly1[last_idx+1], r - last_idx - 1,out_of);

		//gather g2num in g2area
		getRandVec(poly2,gather2_area,gather2_num);
		getRandVec(&poly2[gather2_area],r-gather2_area,v-gather2_num);
	}

	// all rand
	if(refresh_all_rand){
		getRandVec(poly1,r,v);
		getRandVec(poly2,r,v);
	}
	
	// refresh idx

	int err_idx[2000];
	int err_bg = 0;
	for (int i = 0; i < r; i++) {
		if (init_err[i] == 1)err_idx[err_bg++] = i;
	}
	int err_mid = err_bg;
	for (int i = r; i < n; i++) {
		if (init_err[i] == 1)err_idx[err_mid++] = i;
	}
	

	int idx1[r];
	int idx2[r];
	int i1 = 0, i2 = 0;
	for (int i = 0; i < r; i++) {
		if (poly1[i])idx1[i1++] = i;
		if (poly2[i])idx2[i2++] = i;
	}
	idx1[i1] = idx2[i2] = -1;

	matrixMultFast(idx1, idx2, init_err, init_synd, r);

	// TODO check our new decoder first
	// initColumnInteract();

	// change decoder
	int res1= newDecoderFast(); //blackGrayFlipFast();
	// TODO
	//cout<<"dbg idx1"<<endl;
	//for(int i=0;i<v;i++)cout<<idx1[i]<<' ';
	//cout<<endl;

	//int res1 = ourDecoderFast();
	res1 = ourDecoderFast();

	int res2 = res1;
	if (res1 == 0) {
		cout << "poly1:" << endl;
		int xxx=-1000000;
		for (int i = 0; i < v; i++) {
			cout << idx1[i] << ",";
			if(xxx<= ( (r-idx1[i] + idx1[(i+1)%v])%r  )           )xxx=(r-idx1[i] + idx1[(i+1)%v])%r;
		}
		
		cout<<endl<<"width of poly1:"<<r-xxx<<endl;
		cout <<endl<< "poly2:" << endl;
		for (int i = 0; i < v; i++) {
			cout << idx2[i] << ",";
		}
		cout << endl<<"err:" << endl;
		for (int i = 0; i < t; i++) {
			cout << err_idx[i] << ",";
		}cout << endl;

		//eps=1
		int d = err_idx[err_bg - 1];
		int a = err_idx[1];
		int c = err_idx[err_bg - 2];
		int b = err_idx[err_bg - 3];
		if (d - a < small_r || (b + r - d)<small_r) {
			cout << "bad one error" << endl;
			res2 = 1;
		}
		else {
			cout << "good one error" << endl;
		}

		d = idx1[v - 1];
		a = idx1[1];
		c = idx1[v - 2];
		b = idx1[v - 3];
		if (d - a < small_r || (b + r - d)<small_r) {
			cout << "bad one key" << endl;
			res2 = 1;
		}
		else {
			cout << "good one key" << endl;
		}
	}


	// change
	return res1 * 10 + res2;
	
}


// Our new design
void initTripleAll(){

}

int test_triple_decoder_fast(){
	getRandVec(init_err, n, t);
	getRandVec(init_synd, r, 0);

	// rand again
	getRandVec(poly1, r, v);
	getRandVec(poly2, r, v);
	getRandVec(poly3, r, v);

	int similar_p1p2 = 0;
	if(similar_p1p2){
		getRandVec(poly1,r,0);
		getRandVec(poly2,r,0);
		getRandVec(poly3,r,0);
		
		getRandVec(poly2,r,v);

		int same_num = 12;
		//poly1[0] = 1;
		//getRandVec(&poly1[1], small_r-1, v-1);
		// getRandVec(poly1,r,0);
		int tmp_same_num = 0;
		int i;
		for(i=0;i<r;i++){
			if(poly2[i]){
				poly1[i] = 1;
				tmp_same_num++;
			}
			if(tmp_same_num>=same_num){
				break;
			}
		}
		getRandVec(&poly1[i+1],r-1-i,v-same_num);

		tmp_same_num = 0;
		i=0;
		for(i=0;i<r;i++){
			if(poly2[i]){
				poly3[i] = 1;
				tmp_same_num++;
			}
			if(tmp_same_num>=same_num){
				break;
			}
		}
		getRandVec(&poly3[i+1],r-1-i,v-same_num);
	}

	int similar_p1p2p3 = 0;
	if(similar_p1p2p3){
		getRandVec(poly1,r,0);
		getRandVec(poly2,r,0);
		getRandVec(poly3,r,0);
		
		getRandVec(poly2,r,v);

		int same_num = 12;
		//poly1[0] = 1;
		//getRandVec(&poly1[1], small_r-1, v-1);
		// getRandVec(poly1,r,0);
		int tmp_same_num = 0;
		int i;
		while(true){
			int idx = rand() % r;
			if(poly2[idx] && !poly1[idx]){
				poly1[idx] = 1;
				tmp_same_num++;
			}
			if(tmp_same_num>=same_num){
				break;
			}
		}

		while(true){
			int idx = rand() % r;
			if(!poly1[idx]){
				poly1[idx] = 1;
				tmp_same_num++;
			}
			if(tmp_same_num>=v){
				break;
			}
		}

		tmp_same_num = 0;
		i=0;
		while(true){
			int idx = rand() % r;
			if(poly2[idx] && !poly3[idx]){
				poly3[idx] = 1;
				tmp_same_num++;
			}
			if(tmp_same_num>=same_num){
				break;
			}
		}

		while(true){
			int idx = rand() % r;
			if(!poly3[idx]){
				poly3[idx] = 1;
				tmp_same_num++;
			}
			if(tmp_same_num>=v){
				break;
			}
		}
		
	}



	
	// refresh idx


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
	

	tripleMatrixMultFast(idx1,idx2,idx3,init_err,init_synd,r);


	int res1 = tripleDecoderFast();
	if(res1==0){
		cout << "poly1:" << endl;
		for (int i = 0; i < v; i++) {
			cout << idx1[i] << ",";
		}
		
		cout <<endl<< "poly2:" << endl;
		for (int i = 0; i < v; i++) {
			cout << idx2[i] << ",";
		}

		cout <<endl<< "poly3:" << endl;
		for (int i = 0; i < v; i++) {
			cout << idx3[i] << ",";
		}
		cout<<endl<<endl;
	}

	// change
	return res1;
}






int main() {
	srand((unsigned int)time(NULL));
	

	

	printParameters();
	//cout<<"small_r="<<small_r<<endl;

	int succ1 = 0;
	int tot = 0;
	// TODO parallel
	int numProcs = 1; //omp_get_num_procs();
	//numProcs /= 4;
	//cout<<"out of="<<out_of<<endl;
	cout<<"using "<<numProcs<<" cores"<<endl;

	const int max_decode_time = 10000;//50000000000;

	volatile bool flag= false;
	#pragma omp parallel for  shared(flag) num_threads(numProcs)
	for (long long i = 1; i <= max_decode_time; i++) {
		if(flag)continue;
		int res = test_triple_decoder_fast();
		#pragma omp critical 
		{
		tot += 1;
		//succ1 += res;
		succ1 += res; 
		if(tot-succ1 >= 16*1000)flag=true;;
		if (tot % 100000 == 0 || tot==100 || tot==1000||tot==2000||tot==5000) {
			cout<<"????--------------------------"<<endl;
			cout << "tot=" << tot << " succ=" << succ1 << endl;
			//cout << "i=" << i << "succ=" << succ1 << endl;
		}

		}
	}

	cout << "-------------------------\ntot=" << tot << " succ=" << succ1  << endl;
			
	system("pause");
	return 0;
}
